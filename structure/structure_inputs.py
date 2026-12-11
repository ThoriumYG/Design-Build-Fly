# structure_inputs.py
"""
Input values for the structures calculation (TUM DBF WS 2026/27).

Values that are also design variables of the team (analysis_and_optimization/
baseline_design.py) have the SAME name here, so structures.py can simply put
the team's values in. Everything else only the structures team uses.

All values in SI units (m, kg, N, Pa, s, rad).
"# PLACEHOLDER" = still needs a real number from the named team.
"""

import math

import initializations as init

# --- numerics ---
n_stations = 101  # stations per panel, root -> tip

# --- wing (same names as the team design variables) ---
wing_span = 1.5  # tip to tip [m]  # PLACEHOLDER (Aero)
wing_root_chord = 0.20  # [m]  # PLACEHOLDER (Aero)
wing_taper_ratio = 0.7  # tip chord / root chord [-]  # PLACEHOLDER (Aero)
wing_ellipticity = 1.0  # 1 = straight taper, 2 = ellipse [-]  # PLACEHOLDER (Aero)
wing_spar_position = 25.0  # [% chord], this code needs 25
wing_NACA = "2412"  # NACA 4-digit airfoil  # PLACEHOLDER (Aero)
wing_airfoil_file = None  # path to a .dat airfoil file (Selig format); None = use wing_NACA
cm_airfoil = -0.05  # airfoil pitching moment coefficient [-]  # PLACEHOLDER (Aero)

# --- lift shape from Aero (optional) ---
# XFLR5 span table with the columns  y-span  Chord  Ai  Cl  ...  (shape = Chord*Cl).
# The wing stations are then the y values of the file. None = elliptic lift shape.
lift_file = None  # PLACEHOLDER (Aero)
lift_file_y_normalised = True  # True: y-span is y/(b/2) (0..1); False: y-span in metres

# --- V-tail ---
tail_panel_length = 0.25  # true length along one panel [m]  # PLACEHOLDER (Aero)
tail_root_chord = 0.12  # [m]  # PLACEHOLDER (Aero)
tail_tip_chord = 0.10  # [m]  # PLACEHOLDER (Aero)
tail_NACA = "0009"  # PLACEHOLDER (Aero)
tail_angle = math.radians(40.0)  # V angle from horizontal [rad]  # PLACEHOLDER (Aero)
x_tail_le = init.l_boom  # x of the tail root LE from the spar [m]  # PLACEHOLDER (CAD)

# --- tail loads ---
tail_lift = 20.0  # both panels together [N]  # PLACEHOLDER (Performance)
tail_side_force = 10.0  # [N]  # PLACEHOLDER (Performance)

# --- materials ---
rod_strength = 1000e6  # CFRP rod compressive strength [Pa]  # PLACEHOLDER (data sheet)
petg_shear_modulus = 500e6  # [Pa]  # PLACEHOLDER (test)
petg_shear_strength = 15e6  # allowable shear stress [Pa]  # PLACEHOLDER (test)

# --- spar cap rods ---
rod_extension = 0.025  # extra length past the theoretical rod end [m]  # PLACEHOLDER

# --- mass loop ---
spar_mass_guess = 0.055  # start guess for the spar mass [kg]
mass_tolerance = 0.01  # stop when the mass changes less than 1 %
max_iterations = 20

# --- chosen parts (same names as the team design variables) ---
motor = "A30-12M"  # key of init.motors  # PLACEHOLDER (Propulsion)
battery = "3S_2200_20C"  # key of init.batteries  # PLACEHOLDER (Propulsion)
propeller = "APC_9x6"  # key of init.propellers  # PLACEHOLDER (Propulsion)
main_gear = "190x95"  # key of init.main_gears  # PLACEHOLDER (Performance)
n_wheels = 3  # 2 main + 1 nose  # PLACEHOLDER (Performance)
nose_gear_length = 0.10  # nose gear wire [m]  # PLACEHOLDER (Performance)

# --- positions we place (for the CG) ---
# x from the wing spar, negative = forward (same as initializations.py).
# The fixed RFP parts, the motor (init.x_motor) and the propeller (init.x_prop) have
# fixed positions in initializations.py. The RFP limits are checked in failed_checks().
x_battery = -0.130  # RFP: from init.x_batt_min to init.x_batt_max [m]
x_main_gear = 0.040  # RFP: one of init.x_gear_options [m]
x_nose_gear = -0.200  # RFP: one of init.x_gear_options [m]
