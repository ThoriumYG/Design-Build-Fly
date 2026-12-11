"""
taper_ellipticity_analysis.py

Sweeps the wing taper ratio AND the wing ellipticity on a grid and computes the
mission score for every combination. Both set the shape of the chord
distribution, so their best values depend on each other.
All other design variables are taken from BASELINE_DESIGN (fixed root chord
and span, so the wing area changes over the grid).

For every point it also gives the indicators that explain the score
(mass, print time, cost breakdown, T_mission, knockdown factors), see
design_evaluation.py.

Run from the repo root:
    python -m analysis_and_optimization.taper_ellipticity_analysis
"""

import matplotlib.pyplot as plt
import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from analysis_and_optimization.design_evaluation import (EVALUATION_KEYS, evaluate_design,
                                                         format_result)


def taper_ellipticity_analysis(
    taper_ratios=None, ellipticities=None, base_design_variables=None, verbose=False
):
    """Evaluate every (taper ratio, ellipticity) combination.

    Returns a dict of numpy arrays:
        "taper_ratios"  (n_taper,)
        "ellipticities" (n_ell,)
        one (n_ell, n_taper) grid per indicator of design_evaluation.EVALUATION_KEYS
        ("score", "T_mission", "cost_AC", "cost_penalty", "print_time_h", "mass",
        "v_stall", "f_stall", ...), row = ellipticity, column = taper ratio
        "status"        (n_ell, n_taper) array of strings, "" = feasible
    """
    if taper_ratios is None:
        taper_ratios = np.round(np.arange(0.20, 0.50 + 1e-9, 0.05), 2)  # 0.20 ... 0.50
    if ellipticities is None:
        ellipticities = np.round(np.arange(1.0, 2.5 + 1e-9, 0.25), 2)  # 1.00 ... 2.50
    if base_design_variables is None:
        base_design_variables = BASELINE_DESIGN

    taper_ratios = np.asarray(taper_ratios, float)
    ellipticities = np.asarray(ellipticities, float)
    shape = (len(ellipticities), len(taper_ratios))
    res = {key: np.zeros(shape) for key in EVALUATION_KEYS}
    res["status"] = np.empty(shape, dtype=object)

    n_total, n_done = shape[0] * shape[1], 0
    for i, ell in enumerate(ellipticities):
        for j, taper in enumerate(taper_ratios):
            dv = dict(base_design_variables)  # copy, so the baseline is not modified
            dv["wing_taper_ratio"] = float(taper)
            dv["wing_ellipticity"] = float(ell)
            r = evaluate_design(dv)
            for key in EVALUATION_KEYS:
                res[key][i, j] = r[key]
            res["status"][i, j] = r["status"]

            n_done += 1
            if verbose:
                print(f"[{n_done:3d}/{n_total}] ell = {ell:4.2f} | taper = {taper:4.2f} | "
                      + format_result(r))

    res["taper_ratios"] = taper_ratios
    res["ellipticities"] = ellipticities
    return res


def best_design(res):
    """(taper, ellipticity, score) of the highest score in the grid."""
    i, j = np.unravel_index(np.argmax(res["score"]), res["score"].shape)
    return res["taper_ratios"][j], res["ellipticities"][i], res["score"][i, j]


def plot_scores(res):
    """2 x 3 contour plots: score, T_mission, cost_AC, printing penalty, print time,
    mass. Dashed white line: v_stall = 9.5 m/s; red x: design failed."""
    T, E = np.meshgrid(res["taper_ratios"], res["ellipticities"])
    taper_best, ell_best, score_best = best_design(res)
    failed = np.vectorize(bool)(res["status"])

    panels = [("score", "Score [-]"), ("T_mission", "T_mission [s]"),
              ("cost_AC", "cost_AC [EUR]"), ("cost_penalty", "Printing penalty [EUR]"),
              ("print_time_h", "Print time [h]"), ("mass", "Mass [kg]")]
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), sharex=True, sharey=True)
    for ax, (key, label) in zip(axes.flat, panels):
        cf = ax.contourf(T, E, res[key], levels=15, cmap="viridis")
        fig.colorbar(cf, ax=ax, label=label)
        if res["v_stall"].min() < 9.5 < res["v_stall"].max():
            cs = ax.contour(T, E, res["v_stall"], levels=[9.5], colors="w", linestyles="--")
            ax.clabel(cs, fmt="v_stall = 9.5 m/s", fontsize=8)
        if failed.any():
            ax.plot(T[failed], E[failed], "rx", markersize=9, mew=2)
        ax.plot(taper_best, ell_best, "r*", markersize=14)
        ax.set_title(label.split(" [")[0])
    for ax in axes[1]:
        ax.set_xlabel("Wing taper ratio c_tip / c_root [-]")
    for ax in axes[:, 0]:
        ax.set_ylabel("Wing ellipticity [-]")
    fig.suptitle(f"Taper ratio x ellipticity - best (red star): taper = {taper_best:.2f}, "
                 f"ellipticity = {ell_best:.2f}, score = {score_best:.2f}")
    fig.tight_layout()
    plt.show()


def main():
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once
    res = taper_ellipticity_analysis(verbose=True)
    taper_best, ell_best, score_best = best_design(res)
    print(f"\nBest: taper = {taper_best:.2f}, ellipticity = {ell_best:.2f}, "
          f"score = {score_best:.2f}")
    plot_scores(res)


if __name__ == "__main__":
    main()
