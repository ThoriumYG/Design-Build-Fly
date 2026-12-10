# analysis.py
# Runs all steps for one aircraft, with the mass loop:
#     result = StructureAnalysis(inputs)        inputs = dictionary, see default_inputs()
#     result.mass, result.x_cg, result.print_time, result.failed_checks(), ...

import math
import types

import numpy as np

import initializations as init
from . import structure_inputs
from .airfoil import Airfoil
from .geometry import Panel, superellipse_chord
from .loads import PanelLoads, elliptic_lift_shape, read_lift_file, tail_panel_forces
from .sizing import SparCaps, SparWeb, smallest_margin
from .torsion import WingTorsion
from .mass_print import (MassTable, fixed_parts, print_cost, printed_volume, shell_mass,
                         shell_mean_chord)


def default_inputs():
    """All values of structure_inputs.py in one dictionary, e.g. inputs["wing_span"]."""
    return {name: value for name, value in vars(structure_inputs).items()
            if not name.startswith("_") and not isinstance(value, types.ModuleType)}


class StructureAnalysis:
    """All structures results of one aircraft. Everything is calculated when it is made."""

    def __init__(self, inputs):
        self.inputs = inputs
        self.warnings = []
        self.make_geometry()  # steps 0-2
        self.size_tail()  # steps 3-6 for the V-tail (does not depend on the mass)
        self.mass_loop()  # steps 3-7 for the wing
        self.torsion = WingTorsion(self.wing_half, inputs["cm_airfoil"],
                                   inputs["petg_shear_modulus"])  # step 8
        self.make_mass_table()  # step 9
        self.print_and_cost()  # step 9

    def make_geometry(self):
        inp = self.inputs
        if abs(float(inp["wing_spar_position"]) - 25.0) > 1e-9:
            raise ValueError("the structures code needs the spar at 25 % chord")
        if inp["wing_airfoil_file"]:
            wing_airfoil = Airfoil(dat_file=inp["wing_airfoil_file"])
        else:
            wing_airfoil = Airfoil(naca=inp["wing_NACA"])
        half_span = inp["wing_span"] / 2
        wing_chord = superellipse_chord(inp["wing_root_chord"], inp["wing_taper_ratio"],
                                        inp["wing_ellipticity"])

        # lift shape: from Aero's XFLR5 file (then the stations are their y values) or elliptic
        if inp["lift_file"]:
            self.lift_y, self.lift_shape = read_lift_file(inp["lift_file"],
                                                          inp["lift_file_y_normalised"], half_span)
            stations = self.lift_y * half_span
        else:
            self.lift_y, self.lift_shape = elliptic_lift_shape()
            stations = np.linspace(0, half_span, inp["n_stations"])
        self.wing_half = Panel("wing", half_span, wing_airfoil, wing_chord, stations)  # both halves the same

        # V-tail: two panels with a straight taper (= ellipticity 1)
        tail_chord = superellipse_chord(inp["tail_root_chord"],
                                        inp["tail_tip_chord"] / inp["tail_root_chord"], 1.0)
        tail_stations = np.linspace(0, inp["tail_panel_length"], inp["n_stations"])
        tail_airfoil = Airfoil(naca=inp["tail_NACA"])
        self.tail_panels = [Panel("tail_" + str(i + 1), inp["tail_panel_length"], tail_airfoil,
                                  tail_chord, tail_stations) for i in range(2)]

        self.wing_area = 2 * self.wing_half.planform_area
        tail_area_from_above = 2 * self.tail_panels[0].planform_area * math.cos(inp["tail_angle"])
        self.tail_area_ratio = tail_area_from_above / self.wing_area
        if inp["wing_span"] > init.b_max:
            self.warnings.append("wing span is larger than b_max")
        if self.tail_area_ratio > init.tail_area_ratio_max:
            self.warnings.append("tail area seen from above is more than 20 % of the wing area")
        for panel in [self.wing_half] + self.tail_panels:
            if panel.too_thin:
                self.warnings.append(panel.name + ": too thin for the spar, use a thicker "
                                     "airfoil or a bigger chord")

    def size_panel(self, panel, y_shape, lift_shape, force):
        """Steps 3-6 for one panel: loads -> spar caps -> spar web."""
        loads = PanelLoads(panel, y_shape, lift_shape, force)
        caps = SparCaps(panel, loads, self.inputs["rod_strength"], self.inputs["rod_extension"])
        web = SparWeb(panel, loads, self.inputs["petg_shear_strength"])
        return loads, caps, web

    def size_tail(self):
        inp = self.inputs
        self.tail_forces = tail_panel_forces(inp["tail_lift"], inp["tail_side_force"],
                                             inp["tail_angle"])
        y, shape = elliptic_lift_shape()
        self.tail_loads, self.tail_caps, self.tail_webs = [], [], []
        for panel, force in zip(self.tail_panels, self.tail_forces):
            loads, caps, web = self.size_panel(panel, y, shape, force)
            self.tail_loads.append(loads)
            self.tail_caps.append(caps)
            self.tail_webs.append(web)
        self.tail_rod_length = sum(2 * sum(caps.rod_lengths) for caps in self.tail_caps)  # 2 caps
        self.tail_web_volume = sum(web.volume for web in self.tail_webs)

    def mass_loop(self):
        """Step 7: mass -> wing loads -> spar -> new mass, until the mass stops changing."""
        inp = self.inputs
        self.parts = fixed_parts(inp)
        self.fixed_mass = sum(mass for name, mass, x in self.parts)
        self.wing_shell_mass = 2 * shell_mass(self.wing_half)
        self.tail_shell_mass = sum(shell_mass(panel) for panel in self.tail_panels)
        shells = self.wing_shell_mass + self.tail_shell_mass

        self.mass = self.fixed_mass + shells + inp["spar_mass_guess"]
        self.mass_history = [self.mass]
        self.converged = False
        for _ in range(inp["max_iterations"]):
            wing_force = init.n_z * init.SF * self.mass * init.g  # each half carries half of it
            self.wing_loads, self.wing_caps, self.wing_web = self.size_panel(
                self.wing_half, self.lift_y, self.lift_shape, wing_force / 2)
            self.wing_rod_length = 4 * sum(self.wing_caps.rod_lengths)  # 2 caps x 2 halves
            self.wing_web_volume = 2 * self.wing_web.volume
            self.spar_mass = ((self.wing_rod_length + self.tail_rod_length) * init.m_per_l_CFRP
                              + (self.wing_web_volume + self.tail_web_volume) * init.rho_PETG)
            new_mass = self.fixed_mass + shells + self.spar_mass
            change = abs(new_mass - self.mass)
            self.mass = new_mass
            self.mass_history.append(new_mass)
            if change <= inp["mass_tolerance"] * new_mass:
                self.converged = True
                break
        if not self.converged:
            self.warnings.append("mass loop did not converge")

    def make_mass_table(self):
        """Step 9: every part with its mass and x (from the spar) -> centre of gravity."""
        inp = self.inputs
        tail = self.tail_panels[0]
        x_wing_shell = (self.wing_half.airfoil.x_centroid - 0.25) * shell_mean_chord(self.wing_half)
        x_tail_shell = inp["x_tail_le"] + tail.airfoil.x_centroid * shell_mean_chord(tail)
        x_tail_spar = inp["x_tail_le"] + 0.25 * (inp["tail_root_chord"] + inp["tail_tip_chord"]) / 2

        self.mass_table = MassTable()
        self.mass_table.add("wing_shell", self.wing_shell_mass, x_wing_shell)
        self.mass_table.add("wing_spar_rods", self.wing_rod_length * init.m_per_l_CFRP, 0.0)
        self.mass_table.add("wing_spar_web", self.wing_web_volume * init.rho_PETG, 0.0)
        self.mass_table.add("tail_shell", self.tail_shell_mass, x_tail_shell)
        self.mass_table.add("tail_spar_rods", self.tail_rod_length * init.m_per_l_CFRP, x_tail_spar)
        self.mass_table.add("tail_spar_web", self.tail_web_volume * init.rho_PETG, x_tail_spar)
        for name, mass, x in self.parts:
            self.mass_table.add(name, mass, x)
        # x_cg from the wing root LE: the spar is at 25 % of the root chord
        self.x_cg = self.mass_table.x_cg() + 0.25 * inp["wing_root_chord"]

    def print_and_cost(self):
        """Step 9: printing time and cost of all printed parts, length and cost of all rods."""
        volume = 2 * printed_volume(self.wing_half, self.wing_web)  # 2 wing halves
        for panel, web in zip(self.tail_panels, self.tail_webs):
            volume += printed_volume(panel, web)
        self.printed_volume = volume
        self.print_time = volume / init.print_rate
        self.print_cost = print_cost(self.print_time)
        self.rod_length = self.wing_rod_length + self.tail_rod_length
        self.rod_cost = self.rod_length * init.cost_per_l_CFRP

    def failed_checks(self):
        """Names of all checks that did not pass (empty list = the structure is feasible)."""
        failed = []
        if not self.converged:
            failed.append("mass loop did not converge")
        if self.inputs["wing_span"] > init.b_max:
            failed.append("wing span > b_max")
        for panel in [self.wing_half] + self.tail_panels:
            if panel.too_thin:
                failed.append(panel.name + ": too thin for the spar")
        all_caps = [("wing", self.wing_caps)] + list(zip(["tail_1", "tail_2"], self.tail_caps))
        all_webs = [("wing", self.wing_web)] + list(zip(["tail_1", "tail_2"], self.tail_webs))
        for name, caps in all_caps:
            if smallest_margin(caps.margin) < 0:
                failed.append(name + " spar caps: margin < 0")
            if max(caps.rod_lengths) > init.l_spar_cap_max:
                failed.append(name + " spar caps: rod longer than l_spar_cap_max")
        for name, web in all_webs:
            if smallest_margin(web.margin) < 0:
                failed.append(name + " spar web: margin < 0")
        if not self.torsion.ok:
            failed.append("wing tip twist > 4 deg")
        # RFP placement rules
        if not init.x_batt_min <= self.inputs["x_battery"] <= init.x_batt_max:
            failed.append("battery outside the allowed area (x_batt_min .. x_batt_max)")
        for gear in ["x_main_gear", "x_nose_gear"]:
            if not any(abs(self.inputs[gear] - x) < 1e-9 for x in init.x_gear_options):
                failed.append(gear + " is not one of init.x_gear_options")
        return failed
