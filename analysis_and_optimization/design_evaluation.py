"""
design_evaluation.py

Shared helpers for the sweep scripts: evaluate ONE design and return every
number that explains its score, print it as one line, and plot a 1D sweep.

    r = evaluate_design(dv)        dict, keys see EVALUATION_KEYS
    print(format_result(r))
    plot_sweep_1d(x, results, "Wing span b [m]", "wing span")

Why a score is high or low (score = f_TO * f_stall * 200 * T_mission / cost_AC):
  - T_mission       longer recon time -> higher score
  - cost_AC         printing + printing penalty (> 30 h) + bought components
  - f_stall, f_to   knockdown factors (v_stall > 9.5 m/s, d_TO > 45 m)
  - status          why a design failed (structure, take-off, max speed,
                    aerodynamics, ...)

A design whose aerodynamics cannot be computed (e.g. no converged lifting-line
point because XFOIL did not converge for a small tip chord) gets score 0 and
the error in "status", so a sweep or an optimisation keeps running.
"""

import contextlib
import io

import matplotlib.pyplot as plt
import numpy as np

import initializations as init
from aerodynamics import aerodynamics
from performance import mission_sim as msim
from performance.score_calculation import aircraft_cost, calc_score
from propulsion import propulsion
from structure import structures

EVALUATION_KEYS = (
    "mass", "S", "AR", "CL_max", "v_stall", "print_time_h", "cost_printing",
    "cost_penalty", "cost_components", "cost_AC", "T_mission", "d_to",
    "f_stall", "f_to", "P_mission", "score",
)


def evaluate_design(dv):
    """All indicators of one design. Returns a dict with EVALUATION_KEYS and
    "status" ("" = feasible, else the reason mission_sim gave)."""
    structure = structures.structure_result(dv)
    T_print = structure.print_time  # [s]
    cost_printing = init.print_cost_rate * T_print  # 10 EUR/h (RFP eq. 4)
    cost_penalty = structure.print_cost - cost_printing  # RFP eq. 5
    cost_components = propulsion.total_component_cost(dv) + structure.rod_cost
    cost_ac = aircraft_cost(dv)

    S = aerodynamics.wing_area(dv)
    try:
        CL_max = aerodynamics.CL_max(dv)
        v_stall = aerodynamics.stall_speed(structure.mass, S, CL_max)

        out = io.StringIO()  # keep mission_sim's messages to explain failures
        with contextlib.redirect_stdout(out):
            t_mission, d_to = msim.mission_sim(dv, verbose=True)
    except (RuntimeError, ValueError) as err:  # aerodynamics could not be computed
        return _failed_result(structure, S, dv, cost_printing, cost_penalty,
                              cost_components, cost_ac, f"aerodynamics failed: {err}")
    status = ""
    if t_mission <= 0 or np.isinf(d_to):
        lines = [line for line in out.getvalue().splitlines() if line.strip()]
        status = lines[-1] if lines else "not feasible"

    # knockdown factors as in score_calculation.calc_score (RFP eq. 7-9)
    f_stall = 1 / (1 + np.exp(init.k_stall * (v_stall - init.v_stall_ref)))
    f_to = 1 / (1 + np.exp(min(d_to - init.d_TO_ref, 700.0)))
    p_mission = init.k_mission * t_mission / cost_ac

    return {
        "mass": structure.mass, "S": S, "AR": dv["wing_span"] ** 2 / S,
        "CL_max": CL_max, "v_stall": v_stall, "print_time_h": T_print / 3600,
        "cost_printing": cost_printing, "cost_penalty": cost_penalty,
        "cost_components": cost_components, "cost_AC": cost_ac,
        "T_mission": t_mission, "d_to": d_to, "f_stall": f_stall, "f_to": f_to,
        "P_mission": p_mission, "score": calc_score(t_mission, cost_ac, v_stall, d_to),
        "status": status,
    }


def _failed_result(structure, S, dv, cost_printing, cost_penalty, cost_components,
                   cost_ac, status):
    """Result of a design whose aerodynamics failed: score 0, aero values NaN."""
    nan = float("nan")
    return {
        "mass": structure.mass, "S": S, "AR": dv["wing_span"] ** 2 / S,
        "CL_max": nan, "v_stall": nan, "print_time_h": structure.print_time / 3600,
        "cost_printing": cost_printing, "cost_penalty": cost_penalty,
        "cost_components": cost_components, "cost_AC": cost_ac,
        "T_mission": 0.0, "d_to": nan, "f_stall": 0.0, "f_to": 0.0,
        "P_mission": 0.0, "score": 0.0, "status": status,
    }


def format_result(r):
    """One line with the indicators that explain the score."""
    line = (f"m = {r['mass']:5.3f} kg | print = {r['print_time_h']:4.1f} h | "
            f"cost: print {r['cost_printing']:4.0f} + penalty {r['cost_penalty']:6.0f} + "
            f"parts {r['cost_components']:4.0f} = {r['cost_AC']:6.0f} EUR | "
            f"T_mission = {r['T_mission']:5.1f} s | v_stall = {r['v_stall']:4.1f} m/s "
            f"(f = {r['f_stall']:.2f}) | d_to = {r['d_to']:5.1f} m (f = {r['f_to']:.2f}) | "
            f"score = {r['score']:6.2f}")
    if r["status"]:
        line += f" | FAILED: {r['status']}"
    return line


def results_to_arrays(results):
    """List of evaluate_design dicts -> dict of numpy arrays (status as list)."""
    arrays = {key: np.array([r[key] for r in results]) for key in EVALUATION_KEYS}
    arrays["status"] = [r["status"] for r in results]
    return arrays


def plot_sweep_1d(x, results, xlabel, name):
    """2 x 3 panels: score, T_mission, cost breakdown, print time, mass, knockdown
    factors. Failed designs are marked with a red x in every panel."""
    a = results_to_arrays(results)
    x = np.asarray(x)
    failed = np.array([bool(s) for s in a["status"]])
    i_best = int(np.argmax(a["score"]))

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True)
    ax = axes[0, 0]
    ax.plot(x, a["score"], "o-")
    ax.plot(x[i_best], a["score"][i_best], "r*", markersize=14,
            label=f"best: {x[i_best]:g}, score = {a['score'][i_best]:.2f}")
    ax.set_ylabel("Score [-]")
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    ax.plot(x, a["T_mission"], "o-")
    ax.set_ylabel("T_mission [s]")

    ax = axes[0, 2]
    ax.plot(x, a["cost_AC"], "k-o", label="cost_AC (total)")
    ax.plot(x, a["cost_components"], "--", label="bought parts + spar caps")
    ax.plot(x, a["cost_printing"], "--", label="printing (10 EUR/h)")
    ax.plot(x, a["cost_penalty"], "--", label="printing penalty (> 30 h)")
    ax.set_yscale("log")  # the penalty grows exponentially, the other parts stay small
    ax.set_ylabel("Cost [EUR] (log scale)")
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    ax.plot(x, a["print_time_h"], "o-")
    ax.axhline(init.T_print_free / 3600, color="r", ls=":", label="30 h: penalty starts")
    ax.set_ylabel("Print time [h]")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    ax.plot(x, a["mass"], "o-")
    ax.set_ylabel("Mass [kg]")

    ax = axes[1, 2]
    ax.plot(x, a["f_stall"], "o-", label=f"f_stall (v_stall {a['v_stall'].min():.1f}"
                                         f"-{a['v_stall'].max():.1f} m/s)")
    ax.plot(x, a["f_to"], "s-", label="f_TO")
    ax.set_ylim(-0.05, 1.05)
    ax.set_ylabel("Knockdown factor [-]")
    ax.legend(fontsize=8)

    for ax, key in zip(axes.flat, ("score", "T_mission", "cost_AC", "print_time_h",
                                   "mass", "f_stall")):
        if failed.any():
            ax.plot(x[failed], a[key][failed], "rx", markersize=10, mew=2)
        ax.grid(True)
    for ax in axes[1]:
        ax.set_xlabel(xlabel)
    fig.suptitle(f"Score vs. {name}" + ("  (red x = design failed)" if failed.any() else ""))
    fig.tight_layout()
    plt.show()
