# torsion.py
# Step 8: twist of the wing at v_torsion (RFP: tip twist <= 4 deg at 25 m/s)
# The spar at 25 % chord is the shear centre.

import numpy as np

import initializations as init
from .loads import integrate_from_tip


class WingTorsion:
    """Twist along one wing half, 0 at the root [rad]."""

    def __init__(self, panel, cm_airfoil, shear_modulus, speed=init.v_torsion):
        wall = 2 * init.t_shell
        dynamic_pressure = 0.5 * init.rho * speed**2

        # torsion moment per metre m_t = |cm| * q * c^2, added up from the tip to the root
        moment_per_m = abs(cm_airfoil) * dynamic_pressure * panel.chord**2
        torsion_moment = integrate_from_tip(moment_per_m, panel.eta)

        # torsion constant of the closed shell (Bredt): I_T = 4 A_m^2 t / perimeter
        enclosed_area = panel.section_area - panel.section_perimeter * wall / 2
        torsion_constant = 4 * enclosed_area**2 * wall / panel.section_perimeter

        # twist rate M_t/(G I_T), added up from the root to the tip
        rate = torsion_moment / (shear_modulus * torsion_constant)
        pieces = np.diff(panel.eta) * (rate[:-1] + rate[1:]) / 2
        self.twist = np.concatenate([[0.0], np.cumsum(pieces)])
        self.tip_twist = self.twist[-1]
        self.ok = self.tip_twist <= init.twist_tip_max
