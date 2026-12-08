# checks.py
# Step 8: checks that we do once after the mass loop (they do not depend on the mass)
#   a) wing torsion          c) boom torsion
#   (d, the tail area check, is only 2 lines and is in analysis.py)

import math
from dataclasses import dataclass

import numpy as np

import initializations as init


@dataclass
class Torsion_Result:
    m_t: np.ndarray  # torsion moment per metre [N m/m]
    I_T: np.ndarray  # torsion constant [m^4]
    twist: np.ndarray  # twist, 0 at the root [rad]
    twist_tip: float  # twist at the tip [rad]
    passed: bool


@dataclass
class Boom_Result:
    T: float  # torque [N m]
    tau: float  # shear stress [Pa]
    twist: float  # twist of the whole boom [rad]


class Torsion_Check:
    # a) wing torsion at v_torsion (course slides 19-20)
    # the spar at 25 % chord is the shear centre

    def __init__(self, CM, G, v):
        self.CM = CM
        self.G = G
        self.v = v

    def check(self, panel):
        n = panel.n_stations
        eta = panel.eta
        t_wall = 2 * init.t_shell  # the formula uses 2*t_shell
        q = 0.5 * init.rho * self.v**2  # dynamic pressure

        # torsion moment per metre m_t = |CM|*q*c^2, torsion constant I_T (Bredt)
        m_t = np.zeros(n)
        I_T = np.zeros(n)
        for i in range(n):
            m_t[i] = abs(self.CM) * q * panel.c[i]**2
            A_m = panel.A[i] - panel.P[i] * t_wall / 2  # area inside the middle of the wall
            I_T[i] = 4 * A_m**2 * t_wall / panel.P[i]

        # torsion moment M_t: add up m_t from the tip to the root
        M_t = np.zeros(n)
        for i in range(n - 2, -1, -1):
            M_t[i] = M_t[i + 1] + (eta[i + 1] - eta[i]) * (m_t[i] + m_t[i + 1]) / 2

        # twist rate = M_t/(G*I_T), add it up from the root to the tip
        twist_rate = np.zeros(n)
        for i in range(n):
            twist_rate[i] = M_t[i] / (self.G * I_T[i])
        twist = np.zeros(n)
        for i in range(1, n):
            twist[i] = twist[i - 1] + (eta[i] - eta[i - 1]) * (twist_rate[i - 1] + twist_rate[i]) / 2

        twist_tip = twist[n - 1]
        passed = twist_tip <= init.twist_tip_max
        return Torsion_Result(m_t, I_T, twist, twist_tip, passed)


class Boom_Torsion_Check:
    # c) torque on the boom when the two tail panels have different forces
    #   T = (N_1 - N_2)*eta_cp,   J = pi*(D^4 - d^4)/32
    #   tau = T*(D/2)/J,          twist = T*l_boom/(G_boom*J)

    def __init__(self, D, d, G_boom, l_boom):
        self.D = D
        self.d = d
        self.G_boom = G_boom
        self.l_boom = l_boom

    def check(self, N_1, N_2, eta_cp):
        T = abs(N_1 - N_2) * eta_cp
        J = math.pi * (self.D**4 - self.d**4) / 32
        tau = T * (self.D / 2) / J
        twist = T * self.l_boom / (self.G_boom * J)
        return Boom_Result(T, tau, twist)
