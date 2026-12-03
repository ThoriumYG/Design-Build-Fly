"""
propulsion_analysis.py

Tries every combination of motor, propeller and battery from the RFP tables
(init.motors, init.propellers, init.batteries) and computes the mission score
for each. All other design variables (wing, gear, ...) are taken from
BASELINE_DESIGN, so the wing and its XFOIL polars are computed only once.

STATUS (Dec 2026): results are NOT meaningful yet. Until these are implemented,
motor and propeller only change the price, and the ranking is mostly by cost:
  - propulsion.max_thrust and T(v) for thrust_available (constant 12 N now)
  - propulsion.battery_power_over_thrust through prop -> motor -> ESC
    (constant efficiency 0.55 now)
  - structures.aircraft_mass including propulsion.propulsion_weight()
    (constant 2.2 kg now)
The battery model (capacity, C-rate, internal resistance) is already real.

Run from the repo root:
    python -m analysis_and_optimization.propulsion_analysis
"""

import contextlib
import io
import itertools
import math

import pandas as pd

import initializations as init
from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from performance import mission_sim as msim
from performance.score_calculation import aircraft_cost, calc_score
from structure import structures


def _mission_with_reason(dv):
    """Run mission_sim and return (T_mission, d_to, reason). reason is the last
    line mission_sim printed when the design failed, else ""."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        t_mission, d_to = msim.mission_sim(dv, verbose=True)
    reason = ""
    if t_mission <= 0 or math.isinf(d_to):
        lines = [line for line in out.getvalue().splitlines() if line.strip()]
        reason = lines[-1] if lines else "not feasible"
    return t_mission, d_to, reason


def propulsion_analysis(motors=None, propellers=None, batteries=None,
                        base_design_variables=None, verbose=False):
    """Compute the score for every (motor, propeller, battery) combination.

    motors / propellers / batteries: lists of keys of init.motors /
    init.propellers / init.batteries (default: all).
    Returns a pandas DataFrame sorted by score (best first) with the columns
    motor, propeller, battery, cost_AC [EUR], T_mission [s], d_to [m],
    v_stall [m/s], score [-], reason (why a combination failed, else "").
    """
    motors = list(init.motors) if motors is None else list(motors)
    propellers = list(init.propellers) if propellers is None else list(propellers)
    batteries = list(init.batteries) if batteries is None else list(batteries)
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    combos = list(itertools.product(motors, propellers, batteries))
    rows = []
    for k, (motor, prop, batt) in enumerate(combos, start=1):
        dv = dict(base_design_variables)  # copy, so the baseline is not modified
        dv.update({"motor": motor, "propeller": prop, "battery": batt})

        t_mission, d_to, reason = _mission_with_reason(dv)

        m = structures.aircraft_mass(dv)
        S = aerodynamics.wing_area(dv)
        v_stall = aerodynamics.stall_speed(m, S, aerodynamics.CL_max(dv))
        cost = aircraft_cost(dv)
        score = calc_score(t_mission, cost, v_stall, d_to)

        rows.append({
            "motor": motor, "propeller": prop, "battery": batt,
            "cost_AC": cost, "T_mission": t_mission, "d_to": d_to,
            "v_stall": v_stall, "score": score, "reason": reason,
        })
        if verbose:
            status = f"score = {score:7.2f}" if not reason else f"FAILED: {reason}"
            print(f"[{k:3d}/{len(combos)}] {motor:8s} {prop:10s} {batt:12s} | "
                  f"cost = {cost:7.2f} EUR | T_mission = {t_mission:6.1f} s | {status}")

    table = pd.DataFrame(rows).sort_values("score", ascending=False, ignore_index=True)
    return table


def print_results(table, n_best=15):
    """Print the n_best combinations and every combination that failed."""
    cols = ["motor", "propeller", "battery", "cost_AC", "T_mission", "d_to", "v_stall", "score"]
    fmt = {"cost_AC": "{:.2f}".format, "T_mission": "{:.1f}".format,
           "d_to": "{:.1f}".format, "v_stall": "{:.2f}".format, "score": "{:.2f}".format}

    ok = table[table["reason"] == ""]
    failed = table[table["reason"] != ""]

    print(f"\nBest {min(n_best, len(ok))} of {len(ok)} feasible combinations:")
    print(ok[cols].head(n_best).to_string(index=False, formatters=fmt))

    if not failed.empty:
        print(f"\n{len(failed)} combinations failed:")
        print(failed[["motor", "propeller", "battery", "reason"]].to_string(index=False))


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    table = propulsion_analysis(verbose=True)
    print_results(table)


if __name__ == "__main__":
    main()
