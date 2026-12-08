# analysis.py
# Structure_Analysis runs all steps 0-9 in the right order, with the mass loop (step 7).
#
# For the performance team:
#     from Structure.analysis import run_structure
#     result = run_structure(c_root=0.22, m_fixed=1.10)
#     print(result.m)

import math
import os
import sys
from dataclasses import dataclass

# this lets you run this file directly (for example with the VS Code Run button):
# it adds the project folder to the places where Python looks for imports
this_folder = os.path.dirname(os.path.abspath(__file__))
project_folder = os.path.dirname(this_folder)
sys.path.insert(0, project_folder)

import initializations as init
# relative imports (".x" = file x.py in this folder): they work whatever the
# folder is called. Run this file with:  python -m Structure.analysis
from . import structure_inputs as si
from .airfoil import Airfoil
from .geometry import Wing, V_Tail
from .loads import Tabulated_Lift, Beam_Integrator, read_lift_file
from .sizing import Spar_Cap_Sizer, Spar_Web_Sizer
from .checks import Torsion_Check, Boom_Torsion_Check
from .mass_print import Mass_Model, Mass_Budget, Print_Planner, shell_mean_chord, fixed_parts


def default_inputs():
    # all values from structure_inputs.py in one dictionary, e.g. inputs["b"] = si.b
    # vars(si) gives every name defined in that file, so a new value added there
    # is available here automatically
    inputs = dict(vars(si))
    return inputs


@dataclass
class Analysis_Result:
    inputs: dict
    wing: Wing
    v_tail: V_Tail
    # mass loop (step 7)
    m_fixed: float  # non-structure mass used in the loop [kg]
    m: float  # final total mass [kg]
    m_history: list  # mass after every loop, starting with the first guess [kg]
    converged: bool
    m_wing_shell: float  # [kg]
    m_tail_shell: float  # [kg]
    m_spar: float  # rods + webs, wing + tail [kg]
    # wing: only one half is calculated, the other one is the same
    wing_loads: object
    wing_caps: object
    wing_web: object
    rod_length_wing: float  # all wing rods: 2 caps x 2 halves [m]
    # V-tail: lists with one entry per panel
    N_1: float  # force on panel 1 from split_load [N]
    N_2: float  # force on panel 2 from split_load [N]
    tail_loads: list
    tail_caps: list
    tail_webs: list
    rod_length_tail: float  # all tail rods: 2 caps x 2 panels [m]
    # checks (step 8)
    torsion: object
    boom: object
    tail_area_ratio: float  # tail area seen from above / wing area [-]
    # mass table, printing and cost (step 9)
    mass_budget: Mass_Budget
    print_jobs: list
    rod_cost: float  # [EUR]
    warnings: list


class Structure_Analysis:

    def __init__(self, inputs):
        self.inp = inputs
        self.cap_sizer = Spar_Cap_Sizer(inputs["sigma_c"], inputs["l_rod_extension"])
        self.web_sizer = Spar_Web_Sizer(inputs["tau_allow"])

    def run(self):
        inp = self.inp
        warnings = []

        # ---------- steps 0 and 1: airfoils and geometry ----------
        wing_airfoil = Airfoil(inp["wing_airfoil"])
        tail_airfoil = Airfoil(inp["tail_airfoil"])
        if inp["lift_file"] is None:
            # no data from Aero yet: n_stations equally spaced wing stations and the dummy lift
            wing = Wing(inp["b"], inp["c_root"], inp["c_tip"], wing_airfoil, inp["n_stations"],
                        chord_function=inp["wing_chord_function"])
            y_norm = inp["dummy_lift_y"]
            L_shape = inp["dummy_lift_L"]
        else:
            # data from Aero (XFLR5 file): the wing stations are Aero's y values,
            # so the number of stations is the length of their L' vector.
            # y is normalised (0 = root, 1 = tip), so we change it to metres with b/2
            y_norm, L_shape = read_lift_file(inp["lift_file"], inp["lift_file_y_normalised"],
                                             inp["b"] / 2)
            self.check_aero_stations(y_norm, L_shape)
            y_wing = []
            for value in y_norm:
                y_wing.append(value * inp["b"] / 2)
            wing = Wing(inp["b"], inp["c_root"], inp["c_tip"], wing_airfoil, len(y_wing), y_wing,
                        chord_function=inp["wing_chord_function"])
        v_tail = V_Tail(inp["s_p"], inp["c_root_tail"], inp["c_tip_tail"], tail_airfoil,
                        inp["gamma"], inp["n_stations"])
        if inp["b"] > init.b_max:
            warnings.append("wingspan b is larger than b_max")

        # ---------- step 2: fixed mass, shell masses and first mass guess ----------
        # the non-structure parts (with their x for the CG) and their mass
        parts = fixed_parts(inp)
        m_parts = 0.0
        for name, mass, x in parts:
            m_parts = m_parts + mass
        if inp["m_fixed"] is None:
            m_fixed = m_parts
        else:
            m_fixed = inp["m_fixed"]
            if abs(m_fixed - m_parts) > 0.001:
                warnings.append(f"m_fixed = {m_fixed:.3f} kg is not the sum of the parts "
                                f"({m_parts:.3f} kg), the difference has no x_CG")

        mass_model = Mass_Model(m_fixed)
        m_wing_shell = mass_model.shell_mass(wing.panels)
        m_tail_shell = mass_model.shell_mass(v_tail.panels)
        m_shells = m_wing_shell + m_tail_shell
        m = mass_model.total_mass(m_shells, inp["m_spar_guess"])

        # ---------- steps 3-6 for the V-tail ----------
        # (the tail loads do not depend on the mass, so this is done only once)
        N_1, N_2 = v_tail.split_load(inp["L_t"], inp["Y"])
        if inp["use_tail_load_upper_bound"]:
            N_max = v_tail.upper_bound_load(inp["CL_max_tail"], init.v_torsion)
            N_tail = [N_max, N_max]
        else:
            N_tail = [N_1, N_2]

        tail_loads = []
        tail_caps = []
        tail_webs = []
        rod_length_tail = 0.0
        web_volume_tail = 0.0
        for i in range(2):
            panel = v_tail.panels[i]
            # dummy lift shape over the panel (the panel is like one half of a wing,
            # so the whole "wing" carries 2*N and this panel carries N)
            lift = Tabulated_Lift(inp["dummy_lift_y"], inp["dummy_lift_L"], 2 * N_tail[i])
            # sized exactly like a wing half (step 5 for the rods, step 6 for the web)
            loads, caps, web = self.size_panel(panel, lift, N_tail[i])
            tail_loads.append(loads)
            tail_caps.append(caps)
            tail_webs.append(web)
            rod_length_tail = rod_length_tail + 2 * sum(caps.rod_lengths)  # 2 caps
            web_volume_tail = web_volume_tail + web.volume

        # ---------- step 7: mass loop around steps 3-6 for the wing ----------
        m_history = [m]
        converged = False
        for iteration in range(inp["max_iterations"]):
            n_ult = init.n_z * init.SF
            F = n_ult * m * init.g  # F = n_ult*m*g, each half carries F/2

            # Aero's lift shape (or the dummy one), y normalised
            lift = Tabulated_Lift(y_norm, L_shape, F)

            half = wing.panels[0]
            wing_loads, wing_caps, wing_web = self.size_panel(half, lift, F / 2)

            rod_length_wing = 2 * 2 * sum(wing_caps.rod_lengths)  # 2 caps x 2 halves
            web_volume_wing = 2 * wing_web.volume  # 2 halves
            m_spar = mass_model.spar_mass(rod_length_wing + rod_length_tail,
                                          web_volume_wing + web_volume_tail)
            m_new = mass_model.total_mass(m_shells, m_spar)
            m_history.append(m_new)

            change = abs(m_new - m)
            m = m_new
            if change <= inp["mass_tolerance"] * m:
                converged = True
                break

        if not converged:
            warnings.append("mass loop did not converge")
        for warning in wing_caps.warnings:
            warnings.append(warning)
        for caps in tail_caps:
            for warning in caps.warnings:
                warnings.append(warning)

        # ---------- step 8: checks ----------
        torsion = Torsion_Check(inp["CM"], inp["G"], init.v_torsion).check(wing.panels[0])

        boom_check = Boom_Torsion_Check(init.d_boom, inp["d_boom_inner"], inp["G_boom"], init.l_boom)
        boom = boom_check.check(N_1, N_2, tail_loads[0].eta_cp)

        # d) tail area check (only a warning)
        tail_area_ratio = v_tail.S_projected / wing.S
        if tail_area_ratio > init.tail_area_ratio_max:
            warnings.append("tail area seen from above is more than tail_area_ratio_max * S")

        # ---------- step 9: mass table, printing and cost ----------
        mass_budget = self.make_mass_table(wing, v_tail, m_wing_shell, m_tail_shell,
                                           rod_length_wing, rod_length_tail,
                                           web_volume_wing, web_volume_tail,
                                           parts, m_fixed - m_parts)
        print_jobs = self.make_print_jobs(wing, v_tail, wing_web, tail_webs)
        rod_cost = (rod_length_wing + rod_length_tail) * init.cost_per_l_CFRP

        result = Analysis_Result(inp, wing, v_tail, m_fixed, m, m_history, converged, m_wing_shell,
                                 m_tail_shell, m_spar, wing_loads, wing_caps, wing_web,
                                 rod_length_wing, N_1, N_2, tail_loads, tail_caps, tail_webs,
                                 rod_length_tail, torsion, boom, tail_area_ratio,
                                 mass_budget, print_jobs, rod_cost, warnings)
        return result

    def check_aero_stations(self, y, L_prime):
        # Aero's normalised y must go from 0 (root) to 1 (tip) and get bigger every step,
        # otherwise we have no root value (Q_root, M_b_root) or no tip value (Q = M_b = 0)
        if len(y) != len(L_prime):
            raise ValueError("lift file: y and L' must have the same length")
        if len(y) < 2:
            raise ValueError("lift file: need at least 2 points")
        if abs(y[0]) > 1e-6:
            raise ValueError("lift file: first y must be 0 (the root), got " + str(y[0]))
        if abs(y[-1] - 1) > 1e-6:
            raise ValueError("lift file: last y must be 1 (the tip, y is normalised "
                             "with b/2), got " + str(y[-1]))
        for i in range(len(y) - 1):
            if y[i + 1] <= y[i]:
                raise ValueError("lift file: y must increase from root to tip")

    def size_panel(self, panel, lift, F_half):
        # steps 3-6 for one panel (wing half or tail panel): lift -> Q and M_b -> rods -> web
        L_prime = lift.distribution(panel)
        loads = Beam_Integrator(F_half).integrate(panel, L_prime)
        caps = self.cap_sizer.size(panel, loads)
        web = self.web_sizer.size(panel, loads)
        return loads, caps, web

    def make_mass_table(self, wing, v_tail, m_wing_shell, m_tail_shell, rod_length_wing,
                        rod_length_tail, web_volume_wing, web_volume_tail, parts, m_rest):
        # step 9: mass and x_CG of every item (x from the wing spar)
        budget = Mass_Budget()

        # wing: shell at (x_c - 0.25)*c, rods and web are at the spar (x = 0)
        wing_half = wing.panels[0]
        x_wing_shell = (wing_half.airfoil.x_c - 0.25) * shell_mean_chord(wing_half)
        budget.add("wing_shell", m_wing_shell, x_wing_shell)
        budget.add("wing_spar_rods", rod_length_wing * init.m_per_l_CFRP, 0.0)
        budget.add("wing_spar_web", web_volume_wing * init.rho_PETG, 0.0)

        # V-tail: at the tail LE + their own centroid (the tail spar is at 25 % chord)
        tail = v_tail.panels[0]
        x_le = self.inp["x_tail_le"]
        x_tail_shell = x_le + tail.airfoil.x_c * shell_mean_chord(tail)
        x_tail_spar = x_le + 0.25 * (tail.c_root + tail.c_tip) / 2
        budget.add("tail_shell", m_tail_shell, x_tail_shell)
        budget.add("tail_spar_rods", rod_length_tail * init.m_per_l_CFRP, x_tail_spar)
        budget.add("tail_spar_web", web_volume_tail * init.rho_PETG, x_tail_spar)

        # all non-structure parts, each with its own x
        for name, mass, x in parts:
            budget.add(name, mass, x)
        # only if m_fixed was given as a number: the part of it that is not in the list
        if abs(m_rest) > 1e-9:
            budget.add("fixed_mass_rest", m_rest, math.nan)
        return budget

    def make_print_jobs(self, wing, v_tail, wing_web, tail_webs):
        # step 9: every wing half and every tail panel is split into its own print jobs
        planner = Print_Planner()
        jobs = []

        n = self.inp["n_print_jobs_per_wing_half"]
        for panel in wing.panels:
            volume = planner.printed_volume(panel, wing_web.volume)
            for j in range(n):
                jobs.append(planner.job(panel.name + "_" + str(j + 1), volume / n))

        # the V-tail panels are printed separately, like the wing halves
        n = self.inp["n_print_jobs_per_tail_panel"]
        for i in range(2):
            panel = v_tail.panels[i]
            volume = planner.printed_volume(panel, tail_webs[i].volume)
            for j in range(n):
                jobs.append(planner.job(panel.name + "_" + str(j + 1), volume / n))

        return jobs


def run_structure(**overrides):
    # runs everything with the values from structure_inputs.py.
    # you can change values with keywords, for example run_structure(c_root=0.22, m_fixed=1.10)
    inputs = default_inputs()
    for key in overrides:
        if key not in inputs:
            raise KeyError("unknown input: " + key)
        inputs[key] = overrides[key]
    analysis = Structure_Analysis(inputs)
    return analysis.run()


if __name__ == "__main__":
    from .report import Report
    result = run_structure()
    Report(result).print_summary()
