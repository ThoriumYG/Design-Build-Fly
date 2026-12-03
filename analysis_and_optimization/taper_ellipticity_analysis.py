"""
taper_ellipticity_analysis.py

Sweeps the wing taper ratio AND the wing ellipticity on a grid and computes the
mission score for every combination. Both set the shape of the chord
distribution, so their best values depend on each other.
All other design variables are taken from BASELINE_DESIGN (fixed root chord
and span, so the wing area changes over the grid).

Run from the repo root:
    python -m analysis_and_optimization.taper_ellipticity_analysis
"""

import matplotlib.pyplot as plt
import numpy as np

from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from performance import mission_sim as msim
from performance.score_calculation import calc_score
from propulsion import propulsion
from structure import structures


def taper_ellipticity_analysis(
    taper_ratios=None, ellipticities=None, base_design_variables=None, verbose=False
):
    """Compute the score for every (taper ratio, ellipticity) combination.

    Returns a dict of numpy arrays:
        "taper_ratios"  (n_taper,)
        "ellipticities" (n_ell,)
        "score", "T_mission", "d_to", "v_stall", "S"   each (n_ell, n_taper),
        row = ellipticity, column = taper ratio (the layout contour plots expect).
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
    res = {key: np.zeros(shape) for key in ("score", "T_mission", "d_to", "v_stall", "S")}

    n_total, n_done = shape[0] * shape[1], 0
    for i, ell in enumerate(ellipticities):
        for j, taper in enumerate(taper_ratios):
            dv = dict(base_design_variables)  # copy, so the baseline is not modified
            dv["wing_taper_ratio"] = float(taper)
            dv["wing_ellipticity"] = float(ell)

            t_mission, d_to = msim.mission_sim(dv)

            m = structures.aircraft_mass(dv)
            S = aerodynamics.wing_area(dv)
            v_stall = aerodynamics.stall_speed(m, S, aerodynamics.CL_max(dv))

            cost = propulsion.total_component_cost(dv)
            score = calc_score(t_mission, cost, v_stall, d_to)

            for key, value in zip(res, (score, t_mission, d_to, v_stall, S)):
                res[key][i, j] = value

            n_done += 1
            if verbose:
                print(
                    f"[{n_done:3d}/{n_total}] ell = {ell:4.2f} | taper = {taper:4.2f} | "
                    f"S = {S:5.3f} m^2 | T_mission = {t_mission:7.1f} s | "
                    f"d_to = {d_to:5.1f} m | v_stall = {v_stall:4.1f} m/s | score = {score:.2f}"
                )

    res["taper_ratios"] = taper_ratios
    res["ellipticities"] = ellipticities
    return res


def best_design(res):
    """(taper, ellipticity, score) of the highest score in the grid."""
    i, j = np.unravel_index(np.argmax(res["score"]), res["score"].shape)
    return res["taper_ratios"][j], res["ellipticities"][i], res["score"][i, j]


def plot_scores(res):
    """Contour plots of score and T_mission over taper ratio and ellipticity.
    The dashed line marks v_stall = 9.5 m/s (where the stall knockdown starts)."""
    T, E = np.meshgrid(res["taper_ratios"], res["ellipticities"])
    taper_best, ell_best, score_best = best_design(res)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    panels = [("score", "Score [-]"), ("T_mission", "T_mission [s]")]
    for ax, (key, label) in zip(axes, panels):
        cf = ax.contourf(T, E, res[key], levels=15, cmap="viridis")
        fig.colorbar(cf, ax=ax, label=label)
        if res["v_stall"].min() < 9.5 < res["v_stall"].max():
            cs = ax.contour(T, E, res["v_stall"], levels=[9.5], colors="w", linestyles="--")
            ax.clabel(cs, fmt="v_stall = 9.5 m/s", fontsize=8)
        ax.plot(taper_best, ell_best, "r*", markersize=14,
                label=f"best: taper = {taper_best:.2f}, ell = {ell_best:.2f}, "
                      f"score = {score_best:.2f}")
        ax.set_xlabel("Wing taper ratio c_tip / c_root [-]")
        ax.set_title(label.split(" [")[0] + " vs. taper ratio and ellipticity")
    axes[0].set_ylabel("Wing ellipticity [-] (1 = straight taper, 2 = ellipse)")
    axes[0].legend(loc="lower left", fontsize=8)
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
