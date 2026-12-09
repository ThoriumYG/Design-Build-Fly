# main.py
"""
Runs the structures calculation with the values from structure_inputs.py,
prints a summary and saves plots.png in the output folder.

From the project folder:   python Structure/main.py
"""

# True:  use the team BASELINE_DESIGN (analysis_and_optimization/baseline_design.py)
# False: use the values in structure_inputs.py
USE_BASELINE = True

import importlib
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")  # only save the plots to a file, do not open a window
import matplotlib.pyplot as plt
import numpy as np

this_folder = os.path.dirname(os.path.abspath(__file__))
project_folder = os.path.dirname(this_folder)
sys.path.insert(0, project_folder)  # so initializations.py and this folder can be imported

import initializations as init

# this folder as a package, whatever it is called ("Structure" or "structure").
# Take the real name from the disk: Windows accepts any case in the path, Python imports do not.
package = next(name for name in os.listdir(project_folder)
               if name.lower() == os.path.basename(this_folder).lower())
structures = importlib.import_module(package + ".structures")
smallest_margin = importlib.import_module(package + ".sizing").smallest_margin


def check_line(ok, text):
    return ("  [PASS] " if ok else "  [FAIL] ") + text


def print_summary(r):
    print("=" * 70)
    print("Structures - summary")
    print("=" * 70)
    print("Mass loop [kg]: " + " ".join(f"{m:.4f}" for m in r.mass_history))
    print(f"  fixed parts {r.fixed_mass * 1000:.1f} g, wing shell {r.wing_shell_mass * 1000:.1f} g, "
          f"tail shell {r.tail_shell_mass * 1000:.1f} g, spar {r.spar_mass * 1000:.1f} g")
    print(f"Wing half root: shear force {r.wing_loads.shear_force[0]:.2f} N, "
          f"bending moment {r.wing_loads.bending_moment[0]:.2f} N m")
    print(f"V-tail panel forces: {r.tail_forces[0]:.2f} N / {r.tail_forces[1]:.2f} N")

    print("\nChecks")
    print(check_line(r.converged, "mass loop converged"))
    print(check_line(r.inputs["wing_span"] <= init.b_max, "wing span <= b_max"))
    for name, caps, web in [("wing", r.wing_caps, r.wing_web),
                            ("tail_1", r.tail_caps[0], r.tail_webs[0]),
                            ("tail_2", r.tail_caps[1], r.tail_webs[1])]:
        ms = smallest_margin(caps.margin)
        print(check_line(ms >= 0, f"{name} spar caps: {caps.rods[0]} rods at the root, min margin {ms:+.3f}"))
        ms = smallest_margin(web.margin)
        print(check_line(ms >= 0, f"{name} spar web: min margin {ms:+.3f}"))
    longest = max(r.wing_caps.rod_lengths)
    print(check_line(longest <= init.l_spar_cap_max, f"longest rod {longest * 1000:.0f} mm <= l_spar_cap_max"))
    print(check_line(r.torsion.ok, f"wing tip twist {math.degrees(r.torsion.tip_twist):.3f} deg <= 4 deg"))
    print(f"  [INFO] tail area seen from above = {r.tail_area_ratio * 100:.1f} % of the wing area")

    print("\nWing rods per cap: " + ", ".join(f"{length * 1000:.0f} mm" for length in r.wing_caps.rod_lengths)
          + "  (x 2 caps x 2 halves)")
    print(f"All rods: {r.rod_length:.3f} m, {r.rod_cost:.2f} EUR")

    print("\nMass table (x from the spar, + = aft)")
    for name, mass, x in r.mass_table.items:
        print(f"  {name:<18} {mass * 1000:7.1f} g   x = {x * 1000:7.1f} mm")
    print(f"  total {r.mass * 1000:.1f} g, x_CG = {r.x_cg * 1000:.1f} mm from the wing root LE")

    print(f"\nPrinting: {r.printed_volume * 1e6:.0f} cm^3, {r.print_time / 3600:.2f} h, "
          f"{r.print_cost:.2f} EUR (incl. penalty)")
    print(f"\nWarnings: {len(r.warnings)}")
    for warning in r.warnings:
        print("  - " + warning)


def save_plots(r, path):
    """6 plots of the wing half: lift, shear force, bending moment, rods, margins, twist."""
    eta_mm = r.wing_half.eta * 1000
    fig, ax = plt.subplots(2, 3, figsize=(14, 7))
    ax[0, 0].plot(eta_mm, r.wing_loads.lift_per_m)
    ax[0, 0].set_ylabel("lift per metre [N/m]")
    ax[0, 1].plot(eta_mm, r.wing_loads.shear_force)
    ax[0, 1].set_ylabel("shear force [N]")
    ax[0, 2].plot(eta_mm, r.wing_loads.bending_moment)
    ax[0, 2].set_ylabel("bending moment [N m]")
    ax[1, 0].plot(eta_mm, r.wing_caps.rods_needed, label="needed")
    ax[1, 0].step(eta_mm, r.wing_caps.rods, where="post", label="used")
    ax[1, 0].set_ylabel("rods per cap [-]")
    ax[1, 0].legend()
    ax[1, 1].plot(eta_mm, r.wing_caps.margin, label="caps")
    ax[1, 1].plot(eta_mm, r.wing_web.margin, label="web")
    ax[1, 1].axhline(0, color="black")
    ax[1, 1].set_ylim(-0.5, 3)
    ax[1, 1].set_ylabel("margin of safety [-]")
    ax[1, 1].legend()
    ax[1, 2].plot(eta_mm, np.degrees(r.torsion.twist))
    ax[1, 2].set_ylabel("twist at 25 m/s [deg]")
    for a in ax.flat:
        a.set_xlabel("distance from the root [mm]")
        a.grid(True)
    fig.suptitle("Wing half")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    if USE_BASELINE:
        # team baseline (loads Aero and scipy, so it is slower)
        from analysis_and_optimization.baseline_design import BASELINE_DESIGN
        print("Using the team BASELINE_DESIGN")
        result = structures.structure_result(BASELINE_DESIGN)
    else:
        result = structures.structure_result(None)  # values from structure_inputs.py
    print_summary(result)
    output_folder = os.path.join(this_folder, "output")
    os.makedirs(output_folder, exist_ok=True)
    save_plots(result, os.path.join(output_folder, "plots.png"))
    print("\nPlots saved in " + output_folder)
