"""
baseline_design.py

BASELINE_DESIGN: the reference aircraft every analysis starts from. These are
the values that no sub-team calculates. We (team lead / optimiser) choose them,
within the limits the RFP sets.

AERO_SETTINGS: how the aerodynamic calculation is run (XFOIL path, panel
counts, ...). Not design variables. Every entry point calls
    aerodynamics.configure(AERO_SETTINGS)
once before using any aerodynamics output.

WHAT IS `design_variables`?
---------------------------
Every function in every team file takes ONE argument: `design_variables`.
It is a Python dictionary that describes ONE aircraft configuration, i.e. the
numbers WE choose (wing span, wing area, cruise speed, battery, ...).
An analysis changes some of these numbers (e.g. sweeps the wing span) and
keeps the rest from BASELINE_DESIGN. All teams get the same dictionary, so all
teams calculate the SAME aircraft. Each team reads only the keys it needs.

Rules:
- Team files and Performance functions never import BASELINE_DESIGN; they only
  use the `design_variables` they are given. Only analyses, `__main__` test
  blocks and tests import it.
- Analyses never modify BASELINE_DESIGN; they work on a copy:
      dv = {**BASELINE_DESIGN, "wing_span": 1.6}
- When your team needs a new design variable: add it here, with unit and
  meaning, so everybody knows it exists.
- Fixed RFP values (recon speed 20 m/s, minimum max speed 25 m/s, ...) are
  not design variables; they live in initializations.py.

Units: always SI (m, kg, s, N, W, V, A, rad), costs in EUR.
"""

import math
import initializations as init
import os
import sys
from pathlib import Path

import numpy as np

from aerodynamics.aerodynamics import AeroSettings, DragComponent

BASELINE_DESIGN = {
    # --- flight ---
    "cruise_speed": np.arange(11, 26),  # climb + 4 cruise laps [m/s]; RFP: whole number
    # (14.0 ok, 14.5 not allowed), >= v_stall + 3 m/s
    "max_velocity": 25.0,  # highest level-flight speed [m/s]; RFP: >= 25
    # --- wing (Aerodynamics) = the arguments of wing_creation.Wing ---
    # wing area, aspect ratio and MAC are results: aerodynamics.wing_area(dv), ...
    "wing_root_chord": 0.2125,  # chord at the wing root [m]
    "wing_span": 2.0,  # tip to tip [m]; RFP: <= 2.0
    "wing_taper_ratio": 0.175,  # tip chord / root chord [-]
    "wing_ellipticity": 1.5,  # planform exponent [-]; 1 = straight taper, 2 = ellipse
    "wing_tip_twist": -3.0,  # tip twist, negative = washout [deg]; RFP: <= -1 deg
    "wing_spar_position": 25.0,  # spar position [% chord]
    "wing_NACA": "4408",  # NACA 4-digit airfoil (text)
    # --- components (Propulsion) ---
    "battery": "3S_2200_20C",  # key of init.batteries (text)
    "motor": "A30-16M",  # key of init.motors (text)
    "propeller": "APC_9x7.5",  # key of init.propellers (text)
    # --- landing gear (bought parts, cost in propulsion.total_component_cost) ---
    "main_gear": "190x95",  # key of init.main_gears (text)
    "n_wheels": 2,  # wheels 63 mm x 12 mm: 2 main + 1 nose [-]
    "nose_gear_length": 0.15,  # length of nose gear wire [m]; PLACEHOLDER

#V-tail (Aerodynamics) = the arguments of wing_creation.Wing, but for the tail panels
    "tail_panel_length": 0.25,  # true length along one panel (one side) [m]  # PLACEHOLDER (Aero)
    "tail_root_chord": 0.12,  # [m]  # PLACEHOLDER (Aero)
    "tail_tip_chord": 0.10,  # [m]  # PLACEHOLDER (Aero)
    "tail_ellipticity": 1.0,  # planform exponent [-]; 1 = straight taper, 2 = ellipse  # PLACEHOLDER (Aero)
    "tail_NACA": "0009",  # PLACEHOLDER (Aero)
    "x_tail_le": init.l_boom,  # x of the tail root LE from the spar [m]  # PLACEHOLDER (CAD)
    "tail_angle": math.radians(40.0),
}

# Initial Baseline Design
"""
BASELINE_DESIGN = {
    # --- flight ---
    "cruise_speed": np.arange(11, 26),  # climb + 4 cruise laps [m/s]; RFP: whole number
    # (14.0 ok, 14.5 not allowed), >= v_stall + 3 m/s
    "max_velocity": 25.0,  # highest level-flight speed [m/s]; RFP: >= 25
    # --- wing (Aerodynamics) = the arguments of wing_creation.Wing ---
    # wing area, aspect ratio and MAC are results: aerodynamics.wing_area(dv), ...
    "wing_root_chord": 0.25,  # chord at the wing root [m]
    "wing_span": 1.8,  # tip to tip [m]; RFP: <= 2.0
    "wing_taper_ratio": 0.3,  # tip chord / root chord [-]
    "wing_ellipticity": 1.5,  # planform exponent [-]; 1 = straight taper, 2 = ellipse
    "wing_tip_twist": -3.0,  # tip twist, negative = washout [deg]; RFP: <= -1 deg
    "wing_spar_position": 25.0,  # spar position [% chord]
    "wing_NACA": "2410",  # NACA 4-digit airfoil (text)
    # --- components (Propulsion) ---
    "battery": "3S_2200_20C",  # key of init.batteries (text)
    "motor": "A30-16M",  # key of init.motors (text)
    "propeller": "APC_9x7.5",  # key of init.propellers (text)
    # --- landing gear (bought parts, cost in propulsion.total_component_cost) ---
    "main_gear": "190x95",  # key of init.main_gears (text)
    "n_wheels": 3,  # wheels 63 mm x 12 mm: 2 main + 1 nose [-]
    "nose_gear_length": 0.15,  # length of nose gear wire [m]; PLACEHOLDER
}
"""

REPO_ROOT = Path(__file__).resolve().parents[1]
BUNDLED_XFOIL = REPO_ROOT / "tools" / "xfoil" / "windows" / "xfoil.exe"


def xfoil_path():
    """XFOIL_PATH if set, else bundled runner/binary, else `xfoil` on PATH."""
    if os.environ.get("XFOIL_PATH"):
        return os.environ["XFOIL_PATH"]
    if sys.platform == "win32":
        return str(BUNDLED_XFOIL)
    bundled_linux = REPO_ROOT / "tools" / "xfoil" / "linux" / "xfoil"
    if sys.platform.startswith("linux") and bundled_linux.is_file():
        return str(bundled_linux)
    return "xfoil"


AERO_SETTINGS = AeroSettings(
    xfoil_path=xfoil_path(),  # XFOIL executable (see xfoil_path above)
    n_wing_panels=20,  # stations of the wing table (wing_creation.Wing)
    n_llt_panels=30,  # lifting-line panels
    # Drag of everything except the wing (the wing polar only has wing drag).
    # Given as a fixed drag area CD*A [m^2] divided by the wing area, so it does
    # not scale with the wing in span sweeps.
    cd0_components=(
        # fuselage + tail + gear + motor etc. PLACEHOLDER: 0.006 m^2 gives a
        # whole-aircraft CD0 of about 0.03 -> replace with a component buildup.
        DragComponent("rest_of_aircraft", lambda dv, m: 0.006 / m.S),
    ),
)
