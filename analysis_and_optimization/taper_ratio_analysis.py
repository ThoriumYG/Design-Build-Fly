"""
taper_ratio_analysis.py

Sweeps the wing taper ratio and computes the mission score for each value.
The wing area grows with the taper ratio (root chord fixed).
wing_creation.Wing clips taper ratios below 0.05 to 0.05.
All other design variables are taken from BASELINE_DESIGN.

For every value it also gives the indicators that explain the score
(mass, print time, cost breakdown, T_mission, knockdown factors), see
design_evaluation.py.

Run from the repo root:
    python -m analysis_and_optimization.taper_ratio_analysis
"""

import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from analysis_and_optimization.design_evaluation import (evaluate_design, format_result,
                                                         plot_sweep_1d)


def taper_ratio_analysis(taper_ratios=None, base_design_variables=None, verbose=False):
    """Evaluate every wing taper ratio in `taper_ratios` [-].

    Returns (taper_ratios, scores, results): numpy arrays and the list of
    evaluate_design() dicts (one per value, with all indicators).
    """
    if taper_ratios is None:
        taper_ratios = np.round(np.arange(0.10, 0.60 + 1e-9, 0.05), 2)  # 0.10 ... 0.60
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    results = []
    for value in taper_ratios:
        dv = dict(base_design_variables)  # copy, so the baseline is not modified
        dv["wing_taper_ratio"] = float(value)
        r = evaluate_design(dv)
        results.append(r)
        if verbose:
            print(f"taper = {value:4.2f} | " + format_result(r))

    scores = np.array([r["score"] for r in results])
    return np.asarray(taper_ratios), scores, results


def plot_scores(taper_ratios, results):
    """Score and the indicators that explain it, over the wing taper ratio."""
    plot_sweep_1d(taper_ratios, results, "Wing taper ratio c_tip / c_root [-]", "wing taper ratio")


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    taper_ratios, scores, results = taper_ratio_analysis(verbose=True)
    plot_scores(taper_ratios, results)


if __name__ == "__main__":
    main()
