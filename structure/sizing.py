# sizing.py
# Step 5: spar caps made of 1.0 mm CFRP rods
# Step 6: printed spar web (fixed thickness 2*t_shell, only checked)
# Everything here is for ONE panel. Rod lengths are for ONE cap.

import math
from dataclasses import dataclass

import numpy as np

import initializations as init


def margin_of_safety(capacity, load):
    # MS = capacity/load - 1 at every station
    # where there is no load (or no rod) we write NaN ("not a number")
    MS = np.zeros(len(load))
    for i in range(len(load)):
        if load[i] > 0 and capacity[i] > 0:
            MS[i] = capacity[i] / load[i] - 1
        else:
            MS[i] = np.nan
    return MS


@dataclass
class Spar_Cap_Result:
    N_req: np.ndarray  # rods needed per cap [-]
    N: np.ndarray  # rods used per cap [-]
    MS: np.ndarray  # margin of safety [-]
    rod_lengths: list  # length of every rod in one cap, rod 1 first [m]
    warnings: list


@dataclass
class Spar_Web_Result:
    t_web: float  # web thickness [m]
    tau: np.ndarray  # shear stress [Pa]
    MS: np.ndarray  # margin of safety [-]
    volume: float  # web volume [m^3]


class Spar_Cap_Sizer:

    def __init__(self, sigma_c, l_extension):
        self.sigma_c = sigma_c
        self.l_extension = l_extension
        self.A_rod = math.pi / 4 * init.d_CFRP_rod**2  # area of one rod [m^2]

    def size(self, panel, loads):
        n = panel.n_stations
        M_b = np.zeros(n)
        M_rod = np.zeros(n)
        N_req = np.zeros(n)
        N = np.zeros(n, dtype=int)
        capacity = np.zeros(n)

        for i in range(n):
            M_b[i] = abs(loads.M_b[i])
            M_rod[i] = self.A_rod * self.sigma_c * panel.h[i]  # M_rod = A_rod*sigma_c*h
            N_req[i] = M_b[i] / M_rod[i]  # N_req = M_b/M_rod
            N[i] = math.ceil(N_req[i] - 1e-9)  # round up
            if N[i] < 1:
                N[i] = 1  # at least 1 rod goes to the tip

        # never more rods toward the tip: go from the tip to the root
        for i in range(n - 2, -1, -1):
            if N[i] < N[i + 1]:
                N[i] = N[i + 1]

        for i in range(n):
            capacity[i] = N[i] * M_rod[i]
        MS = margin_of_safety(capacity, M_b)

        # rod 1 goes to the tip, rod k ends where N_req = k-1 (plus the extension)
        rod_lengths = [panel.s_p]
        for k in range(2, N[0] + 1):
            end = self.position_where(panel.eta, N_req, k - 1) + self.l_extension
            if end > panel.s_p:
                end = panel.s_p
            rod_lengths.append(end)

        # RFP: no rod may be longer than l_spar_cap_max
        warnings = []
        for k in range(len(rod_lengths)):
            if rod_lengths[k] > init.l_spar_cap_max:
                warnings.append(panel.name + ": rod " + str(k + 1) + " is longer than l_spar_cap_max")

        return Spar_Cap_Result(N_req, N, MS, rod_lengths, warnings)

    def position_where(self, eta, N_req, level):
        # find the station (from the tip) where N_req is still >= level,
        # then interpolate to where N_req is exactly equal to level
        for i in range(len(eta) - 2, -1, -1):
            if N_req[i] >= level:
                fraction = (N_req[i] - level) / (N_req[i] - N_req[i + 1])
                return eta[i] + fraction * (eta[i + 1] - eta[i])
        return 0.0


class Spar_Web_Sizer:
    # the web thickness is fixed: 2 walls, t_web = 2*t_shell.
    # So we do not size it, we only check the shear stress (MS must be >= 0).

    def __init__(self, tau_allow):
        self.tau_allow = tau_allow

    def size(self, panel, loads):
        n = panel.n_stations
        t_web = 2 * init.t_shell  # spar web = 2 x wall thickness

        # shear stress in the web: tau = 1.5*Q/(t_web*h)
        tau = np.zeros(n)
        allowed = np.zeros(n)
        for i in range(n):
            tau[i] = 1.5 * abs(loads.Q[i]) / (t_web * panel.h[i])
            allowed[i] = self.tau_allow
        MS = margin_of_safety(allowed, tau)  # MS = tau_allow/tau - 1

        # web volume = t_web * h * length, trapezes along the panel
        volume = 0.0
        for i in range(n - 1):
            dy = panel.eta[i + 1] - panel.eta[i]  # length of this piece
            volume = volume + t_web * (panel.h[i] + panel.h[i + 1]) / 2 * dy

        return Spar_Web_Result(t_web, tau, MS, volume)
