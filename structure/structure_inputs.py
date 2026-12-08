# structure_inputs.py
"""
Structures-only input values for AEOLUS (TUM DBF WS 2026/27).

Shared team values are in initializations.py (never edited by this tool).
Everything else the structures tool needs is here.

All values in SI units (m, kg, N, Pa, s, rad).
"# PLACEHOLDER" = still needs a real number from the named team.
"""

import math
import os

import initializations as init

# the project folder (the one with "structure" and the airfoil .dat files in it)
project_folder = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# --- numerics ---
n_stations = 101  # stations per panel, root -> tip (5 for hand-calc tests)
# (if lift_file is given, the wing uses Aero's y values instead: n = length of their L')

# --- wing (from Aero) ---
b = 1.5  # wingspan [m]  # PLACEHOLDER (Aero)
c_root = 0.20  # root chord [m]  # PLACEHOLDER (Aero)
c_tip = 0.14  # tip chord [m], unswept  # PLACEHOLDER (Aero)
# chord shape: None = straight taper c_root -> c_tip, or a function chord(eta_norm) [m]
# with eta_norm = 0 (root) .. 1 (tip). structures.py sets Aero's Wing.chord here.
wing_chord_function = None
# wing airfoil: path to a .dat file (Selig format) or a NACA 4-digit name like "NACA2410"
#   (a .dat file: e.g. os.path.join(project_folder, "NACA 2412.dat"), the file must exist)
wing_airfoil = "NACA2412"  # PLACEHOLDER (Aero)
CM = -0.05  # airfoil pitching moment coefficient [-]  # PLACEHOLDER (Aero)
# spar at 25 % chord (also the washout twist axis)

# optional lift distribution from Aero: the XFLR5 span distribution file with the columns
#   y-span  Chord  Ai  Cl  PCd  ICd  CmGeom  CmAirf@chord/4  XTrtop  XTrBot  XCP  BM
# L' shape = Chord*Cl. The wing stations are then the y-span values of the file.
# None = use the dummy lift below with n_stations.
lift_file = None  # e.g. "aero/lift_distribution.txt"  # PLACEHOLDER (Aero)
lift_file_y_normalised = True  # True: y-span is y/(b/2) (0..1); False: y-span is in metres


def make_dummy_lift():
    # DUMMY lift shape, only until Aero sends the real file:
    # elliptic, L' = sqrt(1 - y^2), y normalised (0 = root, 1 = tip).
    # Only the shape matters, the code scales it to the right force.
    y_list = []
    L_list = []
    for i in range(201):
        y = i / 200
        y_list.append(y)
        L_list.append(math.sqrt(1 - y**2))
    return y_list, L_list


# used for the wing when lift_file is None, and always for the V-tail panels
dummy_lift_y, dummy_lift_L = make_dummy_lift()  # PLACEHOLDER (Aero)

# --- V-tail (from Aero) ---
s_p = 0.25  # panel length, true length along the panel [m]  # PLACEHOLDER (Aero)
c_root_tail = 0.12  # [m]  # PLACEHOLDER (Aero)
c_tip_tail = 0.10  # [m]  # PLACEHOLDER (Aero)
tail_airfoil = "NACA0009"  # PLACEHOLDER (Aero)
gamma = math.radians(40.0)  # V angle from horizontal [rad]  # PLACEHOLDER (Aero)
x_tail_le = init.l_boom  # x of the tail root LE from the spar [m]  # PLACEHOLDER (CAD)

# --- tail loads (from Performance) ---
L_t = 20.0  # tail lift, both panels together [N]  # PLACEHOLDER (Performance)
Y = 10.0  # tail side force [N]  # PLACEHOLDER (Performance)
use_tail_load_upper_bound = False  # True: size each panel with N_max = CL_max*q*S_panel
CL_max_tail = 1.0  # CL for the upper bound [-]  # PLACEHOLDER (Aero)

# --- materials ---
sigma_c = 1000e6  # CFRP rod compressive strength [Pa]  # PLACEHOLDER (data sheet)
G = 500e6  # PETG shear modulus [Pa]  # PLACEHOLDER (test)
tau_allow = 15e6  # PETG allowable shear stress [Pa]  # PLACEHOLDER (test)
# spar web thickness is fixed: 2 x wall thickness = 2*init.t_shell (see sizing.py)

# --- tail boom ---
d_boom_inner = 0.010  # boom inner diameter [m] (outer = init.d_boom)  # PLACEHOLDER (data sheet)
G_boom = 5e9  # boom shear modulus [Pa]  # PLACEHOLDER (data sheet)

# --- spar cap rods ---
l_rod_extension = 0.025  # extra length past the theoretical rod end [m]  # PLACEHOLDER

# --- mass loop ---
# fixed (non-structure) mass [kg]:
#   None   = sum of all parts in fixed_parts() (mass_print.py): fixed RFP parts + the motor,
#            battery, propeller and gear chosen below, masses from initializations.py.
#            Same parts as CG_position uses, so mass and CG always fit together.
#   number = use this mass instead (e.g. 1.072); the parts are still used for the CG,
#            the difference is put in the mass table without a position (warning).
m_fixed = None
m_spar_guess = 0.055  # start guess for the spar mass [kg]
mass_tolerance = 0.01  # stop when |m_new - m_old| <= 1 % of m_new
max_iterations = 20

# --- printing ---
n_print_jobs_per_wing_half = 2
n_print_jobs_per_tail_panel = 1  # the two tail panels are printed separately

# --- chosen components, used by fixed_parts() in mass_print.py ---
motor_key = "A30-12M"  # PLACEHOLDER (Propulsion)
battery_key = "3S_2200_20C"  # PLACEHOLDER (Propulsion)
propeller_key = "APC_9x6"  # PLACEHOLDER (Propulsion)
main_gear_key = "190x95"  # PLACEHOLDER (Performance)
l_nose_gear = 0.10  # nose gear wire length [m]  # PLACEHOLDER (Performance)
n_wheels = 3  # 2 on the main gear, 1 on the nose gear  # PLACEHOLDER (Performance)

# --- positions of the parts that are not in init.fixed_components (for CG_position) ---
# x from the wing spar/joiner, negative = forward (same as initializations.py)
x_battery = -0.130  # must be between init.x_batt_min and init.x_batt_max [m]  # PLACEHOLDER (Performance)
x_main_gear = 0.040  # one of init.x_gear_options [m]  # PLACEHOLDER (Performance)
x_nose_gear = -0.200  # one of init.x_gear_options [m]  # PLACEHOLDER (Performance)
