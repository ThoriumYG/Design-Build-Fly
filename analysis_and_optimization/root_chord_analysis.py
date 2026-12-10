"""
root_chord_analysis.py

Sweeps the wing root chord and computes the mission score for each value.
The wing area grows linearly with the root chord.
All other design variables are taken from BASELINE_DESIGN.

For every value it also gives the indicators that explain the score
(mass, print time, cost breakdown, T_mission, knockdown factors), see
design_evaluation.py.

Run from the repo root:
    python -m analysis_and_optimization.root_chord_analysis
"""

import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from analysis_and_optimization.design_evaluation import (evaluate_design, format_result,
                                                         plot_sweep_1d)


def root_chord_analysis(root_chords=None, base_design_variables=None, verbose=False):
    """Evaluate every wing root chord in `root_chords` [m].

    Returns (root_chords, scores, results): numpy arrays and the list of
    evaluate_design() dicts (one per value, with all indicators).
    """
    if root_chords is None:
        root_chords = np.round(np.arange(0.15, 0.30 + 1e-9, 0.01), 2)  # 0.15 ... 0.35 m in 0.01 m steps
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    results = []
    for value in root_chords:
        dv = dict(base_design_variables)  # copy, so the baseline is not modified
        dv["wing_root_chord"] = float(value)
        r = evaluate_design(dv)
        results.append(r)
        if verbose:
            print(f"c_root = {value:5.3f} | " + format_result(r))

    scores = np.array([r["score"] for r in results])
    return np.asarray(root_chords), scores, results


def plot_scores(root_chords, results):
    """Score and the indicators that explain it, over the wing root chord."""
    plot_sweep_1d(root_chords, results, "Wing root chord c_root [m]", "wing root chord")


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    root_chords, scores, results = root_chord_analysis(verbose=True)
    plot_scores(root_chords, results)


if __name__ == "__main__":
    main()
