"""
planform_optimization.py

Finds the best wing planform (span, root chord, taper ratio, ellipticity) in
two stages, without running XFOIL for designs that cannot win.

Stage 1  GRID + STRUCTURES FILTER (bound and prune)
    For every grid point, Structures is run first (milliseconds): structure
    checks, mass, print time and cost_AC need no aerodynamics. Structurally
    infeasible designs are dropped without aerodynamics. The rest are evaluated
    in the order of an ESTIMATED score (CL_max = cl_max_guess), and skipped when
    an optimistic UPPER BOUND of their score is below the best score found:
        score <= 200 * T_ub * f_stall(v_stall with CL_ub) / cost_AC
    CL_ub = largest CL_max seen so far + cl_margin,
    T_ub  = largest T_mission seen so far * (1 + t_margin).
Stage 2  PATTERN SEARCH from the best grid point
    Steps every variable up and down, keeps a step if the score improves, and
    halves the steps when nothing improves (no scipy needed). The span is kept
    <= init.b_max.

One design with new XFOIL polars takes ~15 s, with cached polars ~1 s.
Press Ctrl+C at any time: the best design found so far is still printed.

Run from the repo root:
    python -m analysis_and_optimization.planform_optimization

The bound assumes no unevaluated design has a CL_max more than cl_margin above,
or a T_mission more than t_margin above, the largest values seen so far. If you
change the airfoil or the propulsion between runs, check that this still holds
(or raise the margins).
"""

import itertools
import math
import time

import numpy as np

import initializations as init
from aerodynamics import aerodynamics
from aerodynamics.wing_creation import Wing
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from analysis_and_optimization.design_evaluation import evaluate_design, format_result
from performance.score_calculation import aircraft_cost
from structure import structures

VARIABLES = ("wing_span", "wing_root_chord", "wing_taper_ratio", "wing_ellipticity")

DEFAULT_GRID = {
    "wing_span": np.round(np.arange(1.5, 2.0 + 1e-9, 0.1), 2),  # 6 values [m]
    "wing_root_chord": np.round(np.arange(0.15, 0.27 + 1e-9, 0.02), 2),  # 7 values [m]
    "wing_taper_ratio": np.round(np.arange(0.2, 0.5 + 1e-9, 0.1), 2),  # 4 values [-]
    "wing_ellipticity": np.round(np.arange(1.0, 2.5 + 1e-9, 0.5), 2),  # 4 values [-]
}
# Pattern search: start steps and smallest steps per variable
START_STEPS = {"wing_span": 0.05, "wing_root_chord": 0.01,
               "wing_taper_ratio": 0.05, "wing_ellipticity": 0.25}
MIN_STEPS = {"wing_span": 0.0125, "wing_root_chord": 0.0025,
             "wing_taper_ratio": 0.0125, "wing_ellipticity": 0.0625}
LOWER = {"wing_span": 0.8, "wing_root_chord": 0.08,
         "wing_taper_ratio": 0.05, "wing_ellipticity": 1.0}
UPPER = {"wing_span": init.b_max, "wing_root_chord": 0.5,
         "wing_taper_ratio": 1.0, "wing_ellipticity": 4.0}


def _f_stall(v_stall):
    return 1 / (1 + math.exp(init.k_stall * (v_stall - init.v_stall_ref)))


def cheap_screen(dv):
    """Structures-only screen (no XFOIL). Returns None if the structure is not
    feasible, else a dict with cost_AC, mass, S and print time [h]."""
    structure = structures.structure_result(dv)
    if structure.failed_checks():
        return None
    S = Wing(**aerodynamics.wing_kwargs(dv), n_panels=AERO_SETTINGS.n_wing_panels).area()
    return {"cost": aircraft_cost(dv), "mass": structure.mass, "S": S,
            "print_h": structure.print_time / 3600}


def score_without_t(screen, cl_max):
    """200 * f_stall / cost_AC for a given CL_max (multiply by T_mission)."""
    v_stall = aerodynamics.stall_speed(screen["mass"], screen["S"], cl_max)
    return init.k_mission * _f_stall(v_stall) / screen["cost"]


class Optimizer:
    """Keeps every evaluated design (cache) and the best one."""

    def __init__(self, base_design_variables=None, verbose=True):
        self.base = dict(BASELINE_DESIGN if base_design_variables is None
                         else base_design_variables)
        self.verbose = verbose
        self.cache = {}  # rounded planform tuple -> evaluate_design dict
        self.best = None  # (score, planform dict, result)
        self.t0 = time.time()

    def design(self, planform):
        return {**self.base, **{k: float(v) for k, v in planform.items()}}

    def evaluate(self, planform):
        key = tuple(round(float(planform[k]), 5) for k in VARIABLES)
        if key not in self.cache:
            r = evaluate_design(self.design(planform))
            self.cache[key] = r
            if self.best is None or r["score"] > self.best[0]:
                self.best = (r["score"], dict(planform), r)
            if self.verbose:
                pf = " ".join(f"{planform[k]:.4g}" for k in VARIABLES)
                print(f"  [{len(self.cache):4d} | {time.time() - self.t0:6.0f} s] "
                      f"b c_r taper ell = {pf} | " + format_result(r))
        return self.cache[key]

    def max_seen(self, key):
        """Largest value of key over all evaluated designs (failed designs = NaN ignored)."""
        values = [r[key] for r in self.cache.values() if np.isfinite(r[key])]
        return max(values, default=0.0)

    # ----------------------------------------------------------------- stage 1
    def grid_stage(self, grid=None, cl_max_guess=1.25, cl_margin=0.1, t_margin=0.15,
                   max_evaluations=None):
        grid = DEFAULT_GRID if grid is None else grid
        points = [dict(zip(VARIABLES, values))
                  for values in itertools.product(*(grid[k] for k in VARIABLES))]

        screened = []
        n_structure_failed = 0
        for p in points:
            s = cheap_screen(self.design(p))
            if s is None:
                n_structure_failed += 1
            else:
                screened.append((p, s))
        # most promising first: estimated score with CL_max = cl_max_guess
        screened.sort(key=lambda item: -score_without_t(item[1], cl_max_guess))
        print(f"Stage 1: {len(points)} grid designs, {n_structure_failed} fail the structure "
              f"checks, {len(screened)} left (structures screen: "
              f"{time.time() - self.t0:.1f} s)")

        n_pruned = 0
        for p, s in screened:
            if max_evaluations is not None and len(self.cache) >= max_evaluations:
                print("  stopped: max_evaluations reached")
                break
            if self.best is not None and self.best[0] > 0:
                cl_ub = self.max_seen("CL_max") + cl_margin
                t_ub = (1 + t_margin) * self.max_seen("T_mission")
                if t_ub * score_without_t(s, cl_ub) < self.best[0]:
                    n_pruned += 1
                    continue
            self.evaluate(p)
        print(f"Stage 1 done: {len(self.cache)} designs evaluated with aerodynamics, "
              f"{n_pruned} skipped by the score bound")

    # ----------------------------------------------------------------- stage 2
    def pattern_search(self, start=None, max_evaluations=80):
        if start is None:
            start = self.best[1]
        current = dict(start)
        current_score = self.evaluate(current)["score"]
        steps = dict(START_STEPS)
        n_start = len(self.cache)
        print(f"Stage 2: pattern search from score {current_score:.2f}")
        while any(steps[k] >= MIN_STEPS[k] for k in VARIABLES):
            improved = False
            for k in VARIABLES:
                if steps[k] < MIN_STEPS[k]:
                    continue
                for sign in (+1, -1):
                    if len(self.cache) - n_start >= max_evaluations:
                        print("  stopped: max_evaluations reached")
                        return current, current_score
                    trial = dict(current)
                    trial[k] = float(np.clip(current[k] + sign * steps[k], LOWER[k], UPPER[k]))
                    if trial[k] == current[k]:
                        continue
                    score = self.evaluate(trial)["score"]
                    if score > current_score:
                        current, current_score, improved = trial, score, True
                        break
            if not improved:
                steps = {k: v / 2 for k, v in steps.items()}
        return current, current_score


def print_best(opt, n_top=10):
    rows = sorted(opt.cache.items(), key=lambda kv: -kv[1]["score"])[:n_top]
    print(f"\nTop {len(rows)} designs (b [m], c_root [m], taper, ellipticity):")
    for key, r in rows:
        print(f"  {key[0]:.4g} {key[1]:.4g} {key[2]:.4g} {key[3]:.4g} | " + format_result(r))
    if opt.best is not None:
        print("\nBest planform (paste into BASELINE_DESIGN):")
        for k in VARIABLES:
            print(f'    "{k}": {opt.best[1][k]:.4g},')
    print(f"\n{len(opt.cache)} designs evaluated in {time.time() - opt.t0:.0f} s")


def planform_optimization(grid=None, base_design_variables=None, cl_max_guess=1.25,
                          cl_margin=0.1, t_margin=0.15, max_grid_evaluations=None,
                          max_search_evaluations=80, verbose=True):
    """Stage 1 (grid with structures filter) + stage 2 (pattern search).
    Returns the Optimizer (opt.best = (score, planform, indicators), opt.cache =
    every evaluated design)."""
    opt = Optimizer(base_design_variables, verbose)
    try:
        opt.grid_stage(grid, cl_max_guess, cl_margin, t_margin, max_grid_evaluations)
        if opt.best is not None and opt.best[0] > 0:
            opt.pattern_search(max_evaluations=max_search_evaluations)
        else:
            print("No design with score > 0 in the grid: no pattern search.")
    except KeyboardInterrupt:
        print("\nInterrupted - results so far:")
    print_best(opt)
    return opt


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    planform_optimization()


if __name__ == "__main__":
    main()
