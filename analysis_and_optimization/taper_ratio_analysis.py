"""
taper_ratio_analysis.py

Sweeps the wing taper ratio (tip chord / root chord) and computes the mission
score for each value. All other design variables (span, root chord,
ellipticity, ...) are taken from BASELINE_DESIGN, so the wing area grows with
the taper ratio (larger tip chord at the same root chord).

Run from the repo root:
    python -m analysis_and_optimization.taper_ratio_analysis
"""

import matplotlib.pyplot as plt
import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from performance import mission_sim as msim
from performance.score_calculation import calc_score
from propulsion import propulsion
from structure import structures


def taper_ratio_analysis(taper_ratios=None, base_design_variables=None, verbose=False):
    """Compute the score for every wing taper ratio in `taper_ratios` [-].

    Note: wing_creation.Wing clips taper ratios below 0.05 to 0.05.
    Returns (taper_ratios, scores) as numpy arrays.
    """
    if taper_ratios is None:
        taper_ratios = np.round(np.arange(0.10, 0.60 + 1e-9, 0.05), 2)  # 0.10 ... 0.60
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    scores = np.zeros(len(taper_ratios))
    for i, taper in enumerate(taper_ratios):
        dv = dict(base_design_variables)  # copy, so the baseline is not modified
        dv["wing_taper_ratio"] = float(taper)

        t_mission, d_to = msim.mission_sim(dv)

        m = structures.aircraft_mass(dv)
        S = aerodynamics.wing_area(dv)
        v_stall = aerodynamics.stall_speed(m, S, aerodynamics.CL_max(dv))

        cost = propulsion.total_component_cost(dv)

        scores[i] = calc_score(t_mission, cost, v_stall, d_to)

        if verbose:
            AR = dv["wing_span"] ** 2 / S
            c_tip = taper * dv["wing_root_chord"]
            print(
                f"taper = {taper:4.2f} (c_tip = {c_tip:5.3f} m) | S = {S:5.3f} m^2 | "
                f"AR = {AR:4.1f} | T_mission = {t_mission:7.1f} s | d_to = {d_to:5.1f} m | "
                f"v_stall = {v_stall:4.1f} m/s | score = {scores[i]:.2f}"
            )

    return np.asarray(taper_ratios), scores


def plot_scores(taper_ratios, scores):
    """Plot score over wing taper ratio and mark the best taper ratio."""
    i_best = int(np.argmax(scores))

    fig, ax = plt.subplots()
    ax.plot(taper_ratios, scores, "o-")
    ax.plot(
        taper_ratios[i_best],
        scores[i_best],
        "r*",
        markersize=14,
        label=f"best: taper = {taper_ratios[i_best]:.2f}, score = {scores[i_best]:.2f}",
    )
    ax.set_xlabel("Wing taper ratio c_tip / c_root [-]")
    ax.set_ylabel("Score [-]")
    ax.set_title("Score vs. wing taper ratio")
    ax.grid(True)
    ax.legend()
    fig.tight_layout()
    plt.show()


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    taper_ratios, scores = taper_ratio_analysis(verbose=True)
    plot_scores(taper_ratios, scores)


if __name__ == "__main__":
    main()
