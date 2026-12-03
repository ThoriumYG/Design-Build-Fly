"""
root_chord_analysis.py

Sweeps the wing root chord and computes the mission score for each value.
All other design variables (span, taper, ellipticity, ...) are taken from
BASELINE_DESIGN, so the wing area grows linearly with the root chord.

Run from the repo root:
    python -m analysis_and_optimization.root_chord_analysis
"""

import matplotlib.pyplot as plt
import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from performance import mission_sim as msim
from performance.score_calculation import calc_score
from propulsion import propulsion
from structure import structures


def root_chord_analysis(root_chords=None, base_design_variables=None, verbose=False):
    """Compute the score for every wing root chord in `root_chords` [m].

    Returns (root_chords, scores) as numpy arrays.
    """
    if root_chords is None:
        root_chords = np.round(np.arange(0.15, 0.35 + 1e-9, 0.025), 3)  # 0.150 ... 0.350 m
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    scores = np.zeros(len(root_chords))
    for i, c_root in enumerate(root_chords):
        dv = dict(base_design_variables)  # copy, so the baseline is not modified
        dv["wing_root_chord"] = float(c_root)

        t_mission, d_to = msim.mission_sim(dv)

        m = structures.aircraft_mass(dv)
        S = aerodynamics.wing_area(dv)
        v_stall = aerodynamics.stall_speed(m, S, aerodynamics.CL_max(dv))

        cost = propulsion.total_component_cost(dv)

        scores[i] = calc_score(t_mission, cost, v_stall, d_to)

        if verbose:
            AR = dv["wing_span"] ** 2 / S
            print(
                f"c_root = {c_root:5.3f} m | S = {S:5.3f} m^2 | AR = {AR:4.1f} | "
                f"T_mission = {t_mission:7.1f} s | d_to = {d_to:5.1f} m | "
                f"v_stall = {v_stall:4.1f} m/s | score = {scores[i]:.2f}"
            )

    return np.asarray(root_chords), scores


def plot_scores(root_chords, scores):
    """Plot score over wing root chord and mark the best root chord."""
    i_best = int(np.argmax(scores))

    fig, ax = plt.subplots()
    ax.plot(root_chords, scores, "o-")
    ax.plot(
        root_chords[i_best],
        scores[i_best],
        "r*",
        markersize=14,
        label=f"best: c_root = {root_chords[i_best]:.3f} m, score = {scores[i_best]:.2f}",
    )
    ax.set_xlabel("Wing root chord c_root [m]")
    ax.set_ylabel("Score [-]")
    ax.set_title("Score vs. wing root chord")
    ax.grid(True)
    ax.legend()
    fig.tight_layout()
    plt.show()


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    root_chords, scores = root_chord_analysis(verbose=True)
    plot_scores(root_chords, scores)


if __name__ == "__main__":
    main()
