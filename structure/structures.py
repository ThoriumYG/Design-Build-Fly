# structures.py
"""
STRUCTURES OUTPUTS (TUM Design/Build/Fly WS 2026/27) - the functions the other teams call.

  aircraft_mass(design_variables)       [kg]   take-off mass after the mass loop
  CG_position(design_variables)         [m]    centre of gravity from the wing root LE, + = aft
  printing_time(design_variables)       [s]    all printed parts
  printing_cost(design_variables)       [EUR]  10 EUR/h + penalty above 30 h (RFP eq. 4, 5)
  spar_cap_length(design_variables)     [m]    all CFRP rods, wing + tail
  spar_cap_cost(design_variables)       [EUR]  2 EUR/m
  mass_table(design_variables)          list   every part: (name, mass [kg], x from the wing
                                               spar [m], x from the wing root LE [m]), + = aft
  structure_feasible(design_variables)  bool   all structure checks passed (incl. RFP
                                               battery and gear positions)
  structure_result(design_variables)           everything else (StructureAnalysis, see analysis.py)

design_variables = None  -> the values in structure_inputs.py
design_variables = dict  -> every key that is also a name in structure_inputs.py replaces
                            that value (wing_span, wing_root_chord, wing_taper_ratio,
                            wing_ellipticity, wing_NACA, motor, battery, propeller, main_gear,
                            n_wheels, nose_gear_length, ...). Other keys are ignored.
"""

from .analysis import StructureAnalysis, default_inputs


def aircraft_mass(design_variables):
    return structure_result(design_variables).mass


def CG_position(design_variables):
    return structure_result(design_variables).x_cg


def printing_time(design_variables):
    return structure_result(design_variables).print_time


def printing_cost(design_variables):
    return structure_result(design_variables).print_cost


def spar_cap_length(design_variables):
    return structure_result(design_variables).rod_length


def spar_cap_cost(design_variables):
    return structure_result(design_variables).rod_cost


def mass_table(design_variables):
    result = structure_result(design_variables)
    x_root_le = -0.25 * result.inputs["wing_root_chord"]  # the spar is at 25 % of the root chord
    return [(name, mass, x, x - x_root_le) for name, mass, x in result.mass_table.items]


def structure_feasible(design_variables):
    return len(structure_result(design_variables).failed_checks()) == 0


def structure_result(design_variables):
    inputs = default_inputs()
    if design_variables is not None:
        for key in design_variables:
            if key in inputs:
                inputs[key] = design_variables[key]
    return StructureAnalysis(inputs)
