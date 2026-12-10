"""
wingspan_analysis.py

Sweeps the wing span and computes the mission score for each value.
All other design variables are taken from BASELINE_DESIGN.

For every value it also gives the indicators that explain the score
(mass, print time, cost breakdown, T_mission, knockdown factors), see
design_evaluation.py.

Run from the repo root:
    python -m analysis_and_optimization.wingspan_analysis
"""

import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from analysis_and_optimization.design_evaluation import (evaluate_design, format_result,
                                                         plot_sweep_1d)


def wingspan_analysis(spans=None, base_design_variables=None, verbose=False):
    """Evaluate every wing span in `spans` [m].

    Returns (spans, scores, results): numpy arrays and the list of
    evaluate_design() dicts (one per value, with all indicators).
    """
    if spans is None:
        spans = np.round(np.arange(1.0, 2.0 + 1e-9, 0.1), 2)  # 1.0 ... 2.0 m
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    results = []
    for value in spans:
        dv = dict(base_design_variables)  # copy, so the baseline is not modified
        dv["wing_span"] = float(value)
        r = evaluate_design(dv)
        results.append(r)
        if verbose:
            print(f"b = {value:4.2f} | " + format_result(r))

    scores = np.array([r["score"] for r in results])
    return np.asarray(spans), scores, results


def plot_scores(spans, results):
    """Score and the indicators that explain it, over the wing span."""
    plot_sweep_1d(spans, results, "Wing span b [m]", "wing span")


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    spans, scores, results = wingspan_analysis(verbose=True)
    plot_scores(spans, results)


if __name__ == "__main__":
    main()
