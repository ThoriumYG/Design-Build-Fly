# report.py
# Prints the results, and saves summary.txt, CSV files and a picture with plots.
# Inside the program everything is in SI units, only here we change to mm, g, deg, h.

import math
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")  # only save the plots to a file, do not open a window
import matplotlib.pyplot as plt

import initializations as init
from .mass_print import printing_penalty


def pass_or_fail(ok):
    if ok:
        return "PASS"
    else:
        return "FAIL"


def smallest_margin(MS):
    # smallest margin of safety, we skip the NaN values (stations without load)
    smallest = math.inf
    for value in MS:
        if not math.isnan(value) and value < smallest:
            smallest = value
    return smallest


class Report:

    def __init__(self, result, output_folder="output"):
        self.result = result
        self.output_folder = output_folder

    def summary_text(self):
        r = self.result
        text = ""
        text = text + "=" * 70 + "\n"
        text = text + "AEOLUS structures sizing - summary\n"
        text = text + "=" * 70 + "\n"

        # mass loop
        text = text + "Mass loop [kg]:"
        for m in r.m_history:
            text = text + f" {m:.4f}"
        text = text + f"   converged: {r.converged}\n"
        text = text + f"  m_fixed {r.m_fixed * 1000:.1f} g"
        text = text + f", wing shell {r.m_wing_shell * 1000:.1f} g"
        text = text + f", tail shell {r.m_tail_shell * 1000:.1f} g"
        text = text + f", spar {r.m_spar * 1000:.1f} g\n"

        # loads
        text = text + f"Wing half: Q_root = {r.wing_loads.Q[0]:.2f} N"
        text = text + f", M_b_root = {r.wing_loads.M_b[0]:.2f} N m, k = {r.wing_loads.k:.4f}\n"
        text = text + f"V-tail: N_1 = {r.N_1:.2f} N, N_2 = {r.N_2:.2f} N"
        text = text + f", M_b_root = {r.tail_loads[0].M_b[0]:.3f} / {r.tail_loads[1].M_b[0]:.3f} N m\n"

        # checks
        text = text + "\nChecks\n"
        text = text + f"  [{pass_or_fail(r.converged)}] mass loop converged\n"
        text = text + f"  [{pass_or_fail(r.wing.b <= init.b_max)}] wingspan <= b_max\n"

        ms = smallest_margin(r.wing_caps.MS)
        text = text + f"  [{pass_or_fail(ms >= 0)}] wing spar caps: {r.wing_caps.N[0]} rods at the root, min MS = {ms:+.3f}\n"

        longest = max(r.wing_caps.rod_lengths)
        ok = longest <= init.l_spar_cap_max
        text = text + f"  [{pass_or_fail(ok)}] longest rod {longest * 1000:.0f} mm <= l_spar_cap_max\n"

        ms = smallest_margin(r.wing_web.MS)
        text = text + f"  [{pass_or_fail(ms >= 0)}] wing spar web: t_web = {r.wing_web.t_web * 1000:.2f} mm (2 x t_shell), min MS = {ms:+.3f}\n"

        for i in range(2):
            ms = smallest_margin(r.tail_caps[i].MS)
            text = text + f"  [{pass_or_fail(ms >= 0)}] tail panel {i + 1} spar caps: {r.tail_caps[i].N[0]} rods at the root, min MS = {ms:+.3f}\n"
            ms = smallest_margin(r.tail_webs[i].MS)
            text = text + f"  [{pass_or_fail(ms >= 0)}] tail panel {i + 1} spar web, min MS = {ms:+.3f}\n"

        twist_deg = math.degrees(r.torsion.twist_tip)
        max_deg = math.degrees(init.twist_tip_max)
        text = text + f"  [{pass_or_fail(r.torsion.passed)}] wing tip twist {twist_deg:.3f} deg <= {max_deg:.1f} deg\n"


        text = text + f"  [INFO] boom torsion: T = {r.boom.T:.3f} N m, tau = {r.boom.tau / 1e6:.2f} MPa"
        text = text + f", twist = {math.degrees(r.boom.twist):.2f} deg\n"

        if r.tail_area_ratio <= init.tail_area_ratio_max:
            area_status = "PASS"
        else:
            area_status = "WARN"
        text = text + f"  [{area_status}] tail area seen from above = {r.tail_area_ratio * 100:.1f} % of S"
        text = text + f" (max {init.tail_area_ratio_max * 100:.0f} %)\n"

        # rods
        text = text + "\nWing rods per cap:"
        for length in r.wing_caps.rod_lengths:
            text = text + f" {length * 1000:.0f} mm"
        text = text + "  (x 2 caps x 2 halves)\n"
        text = text + f"Total rod length: wing {r.rod_length_wing:.3f} m, tail {r.rod_length_tail:.3f} m\n"

        # mass table
        text = text + "\nMass table (x_CG from the spar, + = aft)\n"
        for item in r.mass_budget.items:
            text = text + f"  {item.name}: {item.mass * 1000:.1f} g, x_CG = {item.x_CG * 1000:.1f} mm\n"
        text = text + f"  total: {r.mass_budget.total_mass() * 1000:.1f} g\n"
        x_CG = r.mass_budget.x_CG()
        x_CG_LE = x_CG + 0.25 * r.inputs["c_root"]  # spar at 25 % of the root chord
        text = text + f"  x_CG (items where x is known): {x_CG * 1000:.1f} mm from the spar"
        text = text + f" = {x_CG_LE * 1000:.1f} mm from the wing root LE\n"

        # printing
        text = text + "\nPrinting\n"
        print_time = 0.0
        print_cost = 0.0
        for job in r.print_jobs:
            text = text + f"  {job.name}: {job.volume * 1e6:.1f} cm^3, {job.T_print / 3600:.2f} h, {job.cost:.2f} EUR\n"
            print_time = print_time + job.T_print
            print_cost = print_cost + job.cost
        penalty = printing_penalty(print_time)  # on the total print time (RFP eq. 5)
        total_cost = print_cost + penalty + r.rod_cost
        text = text + f"  total {print_time / 3600:.2f} h: printing {print_cost:.2f} EUR + penalty {penalty:.2f} EUR"
        text = text + f" + rods {r.rod_cost:.2f} EUR = {total_cost:.2f} EUR\n"

        # warnings
        text = text + f"\nWarnings: {len(r.warnings)}\n"
        for warning in r.warnings:
            text = text + "  - " + warning + "\n"
        return text

    def print_summary(self):
        print(self.summary_text())

    def save(self):
        # saves everything in the output folder
        r = self.result
        folder = self.output_folder
        if not os.path.exists(folder):
            os.makedirs(folder)

        # 1) summary
        file = open(os.path.join(folder, "summary.txt"), "w")
        file.write(self.summary_text())
        file.close()

        # 2) stations, one file per panel
        self.save_stations(os.path.join(folder, "stations_wing.csv"), r.wing.panels[0],
                           r.wing_loads, r.wing_caps, r.wing_web)
        self.save_stations(os.path.join(folder, "stations_tail_1.csv"), r.v_tail.panels[0],
                           r.tail_loads[0], r.tail_caps[0], r.tail_webs[0])
        self.save_stations(os.path.join(folder, "stations_tail_2.csv"), r.v_tail.panels[1],
                           r.tail_loads[1], r.tail_caps[1], r.tail_webs[1])

        # 3) rod lengths (wing: 2 caps x 2 halves = 4 pieces, tail panel: 2 caps = 2 pieces)
        file = open(os.path.join(folder, "rod_lengths.csv"), "w")
        file.write("panel,rod,length_m,pieces\n")
        for k in range(len(r.wing_caps.rod_lengths)):
            file.write(f"wing,{k + 1},{r.wing_caps.rod_lengths[k]:.4f},4\n")
        for i in range(2):
            for k in range(len(r.tail_caps[i].rod_lengths)):
                file.write(f"tail_{i + 1},{k + 1},{r.tail_caps[i].rod_lengths[k]:.4f},2\n")
        file.close()

        # 4) mass table, with an empty column for the weighed mass
        file = open(os.path.join(folder, "mass_table.csv"), "w")
        file.write("item,mass_kg,x_CG_m,weighed_mass_kg\n")
        for item in r.mass_budget.items:
            file.write(f"{item.name},{item.mass:.5f},{item.x_CG:.5f},\n")
        file.close()

        # 5) plots
        self.save_plots(os.path.join(folder, "plots.png"))

    def save_stations(self, path, panel, loads, caps, web):
        file = open(path, "w")
        file.write("eta_m,c_m,h_m,L_prime_N_per_m,Q_N,M_b_Nm,N_req,N,MS_cap,tau_web_Pa,MS_web\n")
        for i in range(panel.n_stations):
            line = f"{panel.eta[i]:.6g},{panel.c[i]:.6g},{panel.h[i]:.6g},{loads.L_prime[i]:.6g},"
            line = line + f"{loads.Q[i]:.6g},{loads.M_b[i]:.6g},{caps.N_req[i]:.6g},{caps.N[i]},"
            line = line + f"{caps.MS[i]:.6g},{web.tau[i]:.6g},{web.MS[i]:.6g}\n"
            file.write(line)
        file.close()

    def save_plots(self, path):
        # 6 plots of the wing half: L', Q, M_b, rods, margins, twist
        r = self.result
        eta_mm = r.wing_loads.eta * 1000

        fig, ax = plt.subplots(2, 3, figsize=(14, 7))

        ax[0, 0].plot(eta_mm, r.wing_loads.L_prime)
        ax[0, 0].set_ylabel("L' [N/m]")

        ax[0, 1].plot(eta_mm, r.wing_loads.Q)
        ax[0, 1].set_ylabel("Q [N]")

        ax[0, 2].plot(eta_mm, r.wing_loads.M_b)
        ax[0, 2].set_ylabel("M_b [N m]")

        ax[1, 0].plot(eta_mm, r.wing_caps.N_req, label="required")
        ax[1, 0].step(eta_mm, r.wing_caps.N, where="post", label="used")
        ax[1, 0].set_ylabel("rods per cap [-]")
        ax[1, 0].legend()

        ax[1, 1].plot(eta_mm, r.wing_caps.MS, label="caps")
        ax[1, 1].plot(eta_mm, r.wing_web.MS, label="web")
        ax[1, 1].axhline(0, color="black")
        ax[1, 1].set_ylim(-0.5, 3)
        ax[1, 1].set_ylabel("margin of safety [-]")
        ax[1, 1].legend()

        ax[1, 2].plot(eta_mm, np.degrees(r.torsion.twist))
        ax[1, 2].set_ylabel("twist at v_torsion [deg]")

        for row in range(2):
            for col in range(3):
                ax[row, col].set_xlabel("eta from root [mm]")
                ax[row, col].grid(True)

        fig.suptitle("Wing half")
        fig.tight_layout()
        fig.savefig(path)
        plt.close(fig)
