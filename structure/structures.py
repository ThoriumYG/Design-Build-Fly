# structures.py
"""
=============================================================================
 STRUCTURES OUTPUTS  (TUM Design/Build/Fly WS 2026/27)
=============================================================================

The functions in this file are what the other teams call. Names, arguments,
return types and units are the same as in the team template. Every value is
taken from our structures loop (steps 0-9 with the mass loop, see analysis.py);
nothing here is a hand number. One run takes about 0.015 s.

WHAT WE GIVE TO OTHER TEAMS
---------------------------
  aircraft_mass(design_variables)       [kg]   -> Performance, Aerodynamics
  CG_position(design_variables)         [m]    -> Aerodynamics (static margin)
  printing_time(design_variables)       [s]    -> Performance
  printing_cost(design_variables)       [EUR]  -> Performance (cost_AC: printing + penalty)
  spar_cap_length(design_variables)     [m]    -> all CFRP rods, wing + tail
  spar_cap_cost(design_variables)       [EUR]  -> Performance (cost_AC: CFRP rods)
  structure_feasible(design_variables)  bool   -> optimiser (all checks passed?)
  structure_result(design_variables)           -> everything else (loads, rods,
                                                  mass table, print jobs, ...)

WHAT WE TAKE FROM OTHER TEAMS (through design_variables)
--------------------------------------------------------
  design_variables = None  -> only the values in structure_inputs.py
                              (for testing our code on its own)
  design_variables = dict  -> the team aircraft (see baseline_design.py):
     wing keys (wing_span, wing_root_chord, wing_taper_ratio, wing_ellipticity,
       wing_spar_position, wing_NACA, ...) -> Aero's own Wing object
       (aerodynamics.wing_kwargs + wing_creation.Wing): span, chord shape
       incl. ellipticity, airfoil. If one wing key is given, all are needed.
     "motor", "battery", "propeller", "main_gear", "n_wheels", "nose_gear_length"
       -> the chosen parts (masses from initializations.py)
     any key with the same name as a value in structure_inputs.py
     (for example "m_fixed", "x_battery", "L_t") is used as it is,
     after the translation above. All other keys are ignored.
  Still from structure_inputs.py (nobody sends them yet): V-tail geometry,
  tail loads, materials, part positions, and the SHAPE of the wing lift
  (elliptic). The size of the wing lift is n_z*SF*m*g from our mass loop.
  (aerodynamics.lift_dist_* is not used here: it calls aircraft_mass itself.)

Load case rules (RFP): n_z = 6, safety factor 1.5, torsion at tip <= 4 deg at 25 m/s.
Units: SI (m, kg, s, N, Pa, rad), costs in EUR.
"""

import math
import os
import sys

# the project folder on the import path, for initializations.py and the other teams;
# when another team imports this file it is already there and this changes nothing
project_folder = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if project_folder not in sys.path:
    sys.path.insert(0, project_folder)

import initializations as init
# relative imports (".x" = file x.py in this folder): they work whatever the
# folder is called. Run this file with:  python -m Structure.structures
from .analysis import default_inputs, Structure_Analysis
from .mass_print import printing_penalty


# team keys (baseline_design.py) -> our names (structure_inputs.py)
COMPONENT_KEYS = {
    "motor": "motor_key",
    "battery": "battery_key",
    "propeller": "propeller_key",
    "main_gear": "main_gear_key",
    "n_wheels": "n_wheels",
    "nose_gear_length": "l_nose_gear",
}


# ============================================================================
# OUTPUTS (other teams call these)
# ============================================================================
def aircraft_mass(design_variables):
    """Total take-off mass after the mass loop [kg].
    = fixed parts (RFP parts, motor, battery, propeller, gear)
      + wing shell + tail shell + spar (rods + webs).
    Used by: Performance (every phase), Aerodynamics."""
    return structure_result(design_variables).m


def CG_position(design_variables):
    """Centre of gravity x_CG from the wing root leading edge [m],
    + = towards the tail (same reference as aerodynamics.NP_position).

    Every item of our mass table has its x from the spar (structure parts from
    the sizing, all other parts from initializations.py). The spar is at 25 %
    of the root chord, so the root LE is 0.25*c_root in front of it."""
    result = structure_result(design_variables)
    x_CG_from_spar = result.mass_budget.x_CG()
    return x_CG_from_spar + 0.25 * result.inputs["c_root"]


def printing_time(design_variables):
    """Total printing time of all printed parts (all print jobs) [s].
    Used by: Performance."""
    return total_print_time(structure_result(design_variables))


def printing_cost(design_variables):
    """Printing cost + printing penalty cost [EUR] (RFP p. 8, eq. 4 and 5):
        cost_printing = T_print * 10 EUR/h
        cost_penalty  = e^(0.4 * (T_print - 30 h))  [EUR]
    T_print = printing_time (all parts together).
    Used by: Performance (cost_AC in the score, together with
    propulsion.total_component_cost)."""
    T_print = printing_time(design_variables)  # [s]
    return init.print_cost_rate * T_print + printing_penalty(T_print)


def spar_cap_length(design_variables):
    """Total length of all CFRP spar cap rods, wing + tail [m]
    (from the spar sizing: rods per cap from the bending moment)."""
    result = structure_result(design_variables)
    return result.rod_length_wing + result.rod_length_tail


def spar_cap_cost(design_variables):
    """Cost of the CFRP spar cap rods [EUR] = length * 2 EUR/m (RFP table 2).
    Used by: Performance (cost_AC, together with propulsion.total_component_cost)."""
    return init.cost_per_l_CFRP * spar_cap_length(design_variables)


def structure_feasible(design_variables):
    """True if the structure passes every check [bool]:
    mass loop converged, b <= b_max, all spar caps and webs with MS >= 0,
    no rod longer than l_spar_cap_max, tip twist <= 4 deg.
    (The tail area ratio is only a warning and is not checked here.)"""
    return len(failed_checks(structure_result(design_variables))) == 0


def structure_result(design_variables):
    """Runs our structures loop for this aircraft and returns the whole
    Analysis_Result (see analysis.py), for anything not covered above:
      .m, .m_fixed, .m_wing_shell, .m_tail_shell, .m_spar   masses [kg]
      .wing_loads.Q / .M_b                                  root = index 0
      .wing_caps.N, .wing_caps.rod_lengths                  rods per cap
      .torsion.twist_tip  [rad]   .boom   .tail_area_ratio
      .mass_budget.items  (name, mass, x_CG from the spar)
      .print_jobs  (name, volume, T_print, cost)   .rod_cost   .warnings"""
    inputs = structure_inputs_for(design_variables)
    return Structure_Analysis(inputs).run()


# ============================================================================
# HELPERS
# ============================================================================
def structure_inputs_for(design_variables):
    """Our input dictionary (structure_inputs.py) with the values of this
    aircraft put in. See the top of this file for which keys are used."""
    inputs = default_inputs()
    if design_variables is None:
        return inputs

    # wing from Aerodynamics: their Wing object, so span, chord shape and airfoil
    # are exactly theirs. (imported here, not at the top, because
    # aerodynamics.py imports this file too)
    from aerodynamics import aerodynamics
    from aerodynamics.wing_creation import Wing

    if any(key in design_variables for key in aerodynamics.WING_KEYS):
        wing = Wing(**aerodynamics.wing_kwargs(design_variables), n_panels=20)
        if abs(wing.spar_position - 0.25) > 1e-9:
            raise ValueError("Structures: the spar must be at 25 % chord, "
                             "wing_spar_position is " + str(wing.spar_position * 100))
        inputs["b"] = wing.wing_span
        inputs["c_root"] = wing.root_chord
        inputs["c_tip"] = wing.root_chord * wing.taper_ratio
        inputs["wing_chord_function"] = wing.chord  # chord(eta_norm) incl. ellipticity
        inputs["wing_airfoil"] = "NACA" + wing.NACA

    # chosen parts
    for team_key in COMPONENT_KEYS:
        if team_key in design_variables:
            inputs[COMPONENT_KEYS[team_key]] = design_variables[team_key]

    # keys with our own names (these win)
    for key in design_variables:
        if key in inputs:
            inputs[key] = design_variables[key]
    return inputs


def total_print_time(result):
    """Sum of the print times of all print jobs [s]."""
    total_time = 0.0
    for job in result.print_jobs:
        total_time = total_time + job.T_print
    return total_time


def failed_checks(result):
    """List with the name of every check that did not pass (empty = all passed)."""
    failed = []
    if not result.converged:
        failed.append("mass loop did not converge")
    if result.wing.b > init.b_max:
        failed.append("wingspan b > b_max")
    all_caps = [("wing", result.wing_caps)]
    all_webs = [("wing", result.wing_web)]
    for i in range(2):
        all_caps.append(("tail panel " + str(i + 1), result.tail_caps[i]))
        all_webs.append(("tail panel " + str(i + 1), result.tail_webs[i]))
    for name, caps in all_caps:
        if smallest_margin(caps.MS) < 0:
            failed.append(name + " spar caps: MS < 0")
        if max(caps.rod_lengths) > init.l_spar_cap_max:
            failed.append(name + " spar caps: rod longer than l_spar_cap_max")
    for name, web in all_webs:
        if smallest_margin(web.MS) < 0:
            failed.append(name + " spar web: MS < 0")
    if not result.torsion.passed:
        failed.append("wing tip twist > twist_tip_max")
    return failed


def smallest_margin(MS):
    # smallest margin of safety, NaN values (stations without load) are skipped
    smallest = math.inf
    for value in MS:
        if not math.isnan(value) and value < smallest:
            smallest = value
    return smallest


if __name__ == "__main__":
    # quick check: the outputs with structure_inputs.py only, then with the baseline design
    cases = [("structure_inputs.py only", None)]
    try:
        from analysis_and_optimization.baseline_design import BASELINE_DESIGN
        cases.append(("BASELINE_DESIGN", BASELINE_DESIGN))
    except ImportError as error:
        print("(BASELINE_DESIGN skipped, aerodynamics cannot be imported:", error, ")")

    for label, dv in cases:
        print("---", label, "---")
        print("aircraft_mass      =", round(aircraft_mass(dv), 4), "kg")
        print("CG_position        =", round(CG_position(dv), 4), "m from the wing root LE")
        print("printing_time      =", round(printing_time(dv) / 3600, 2), "h")
        print("printing_cost      =", round(printing_cost(dv), 2), "EUR (incl. penalty)")
        print("spar_cap_length    =", round(spar_cap_length(dv), 3), "m")
        print("spar_cap_cost      =", round(spar_cap_cost(dv), 2), "EUR")
        print("structure_feasible =", structure_feasible(dv),
              failed_checks(structure_result(dv)))
