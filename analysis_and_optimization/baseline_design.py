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

import os

import numpy as np

from aerodynamics.aerodynamics import AeroSettings

BASELINE_DESIGN = {
    # --- flight ---
    "cruise_speed": np.arange(11, 26),  # climb + 4 cruise laps [m/s]; RFP: whole number
    # (14.0 ok, 14.5 not allowed), >= v_stall + 3 m/s
    "max_velocity": 25.0,  # highest level-flight speed [m/s]; RFP: >= 25
    # --- wing (Aerodynamics) = the arguments of wing_creation.Wing ---
    # wing area, aspect ratio and MAC are results: aerodynamics.wing_area(dv), ...
    "wing_root_chord": 0.20,  # chord at the wing root [m]
    "wing_span": 2.0,  # tip to tip [m]; RFP: <= 2.0
    "wing_taper_ratio": 0.2,  # tip chord / root chord [-]
    "wing_ellipticity": 1.5,  # planform exponent [-]; 1 = straight taper, 2 = ellipse
    "wing_tip_twist": -3.0,  # tip twist, negative = washout [deg]; RFP: <= -1 deg
    "wing_spar_position": 25.0,  # spar position [% chord]
    "wing_NACA": "2410",  # NACA 4-digit airfoil (text)
    # --- components (Propulsion) ---
    "battery": "3S_2200_20C",  # key of init.batteries (text)
    "motor": "A30-22S",  # key of init.motors (text)
    "propeller": "APC_9x6",  # key of init.propellers (text)
}

AERO_SETTINGS = AeroSettings(
    xfoil_path=os.environ.get("XFOIL_PATH", r"C:\Users\nikov\Desktop\Studies\Master\Softwares\XFOIL6.99 (1)\xfoil.exe"),  # XFOIL executable
    n_wing_panels=20,  # stations of the wing table (wing_creation.Wing)
    n_llt_panels=30,  # lifting-line panels
    n_re=6,  # XFOIL Reynolds numbers per flight speed
)
