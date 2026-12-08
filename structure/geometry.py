# geometry.py
# Step 1: geometry of every panel at every station
# Step 2: volume V and wetted area S_wet of every panel
#
# A Panel is one wing half or one V-tail panel (no sweep of the spar line).
# Chord: straight taper from c_root to c_tip, or any shape from chord_function
# (e.g. Aero's superellipse wing: chord_function(eta_norm), eta_norm = 0 root .. 1 tip).
# The stations eta go along the panel from the root (0) to the tip (s_p).

import math

import numpy as np

import initializations as init


class Panel:

    def __init__(self, name, c_root, c_tip, s_p, airfoil, n_stations, stations=None,
                 chord_function=None):
        self.name = name
        self.c_root = c_root
        self.c_tip = c_tip
        self.s_p = s_p  # real length of the panel [m]
        self.airfoil = airfoil

        # the stations: either n_stations equally spaced ones,
        # or the positions given in 'stations' (e.g. the y values from Aero)
        if stations is None:
            self.eta = np.zeros(n_stations)
            for i in range(n_stations):
                self.eta[i] = s_p * i / (n_stations - 1)
        else:
            self.eta = np.array(stations, dtype=float)
            n_stations = len(self.eta)
        self.n_stations = n_stations

        # step 1: values at every station
        self.c = np.zeros(n_stations)  # chord [m]
        self.A = np.zeros(n_stations)  # cross section area [m^2]
        self.P = np.zeros(n_stations)  # outline length [m]
        self.h = np.zeros(n_stations)  # distance between the two spar caps [m]
        for i in range(n_stations):
            if chord_function is None:
                self.c[i] = c_root - (c_root - c_tip) * self.eta[i] / s_p
            else:
                self.c[i] = chord_function(self.eta[i] / s_p)
            self.A[i] = airfoil.a * self.c[i]**2
            self.P[i] = airfoil.p * self.c[i]
            # spar depth minus 2 shells (each 2*t_shell) minus one rod diameter
            self.h[i] = airfoil.t_25 * self.c[i] - 2 * (2 * init.t_shell) - init.d_CFRP_rod
            if self.h[i] <= 0:
                raise ValueError(name + ": section too thin for the spar (h <= 0). "
                                 "Use a thicker airfoil or a bigger chord.")

        # step 2 (course formula, RFP S12/S13):
        # volume of each piece = frustum, wetted area of each piece = trapeze
        self.V_seg = np.zeros(n_stations - 1)
        self.S_seg = np.zeros(n_stations - 1)
        self.V = 0.0
        self.S_wet = 0.0
        self.S_ref = 0.0  # planform area of the panel [m^2]
        for i in range(n_stations - 1):
            dy = self.eta[i + 1] - self.eta[i]  # length of this piece
            A1 = self.A[i]
            A2 = self.A[i + 1]
            self.V_seg[i] = dy / 3 * (A1 + A2 + math.sqrt(A1 * A2))
            self.S_seg[i] = dy * (self.P[i] + self.P[i + 1]) / 2
            self.V = self.V + self.V_seg[i]
            self.S_wet = self.S_wet + self.S_seg[i]
            self.S_ref = self.S_ref + dy * (self.c[i] + self.c[i + 1]) / 2


class Wing:
    # two wing halves that are mirror images, each one is b/2 long

    def __init__(self, b, c_root, c_tip, airfoil, n_stations, stations=None,
                 chord_function=None):
        self.b = b
        right = Panel("wing_right", c_root, c_tip, b / 2, airfoil, n_stations, stations,
                      chord_function)
        left = Panel("wing_left", c_root, c_tip, b / 2, airfoil, n_stations, stations,
                     chord_function)
        self.panels = [right, left]
        self.S = right.S_ref + left.S_ref  # wing area [m^2]


class V_Tail:
    # two tail panels at +gamma and -gamma from horizontal

    def __init__(self, s_p, c_root, c_tip, airfoil, gamma, n_stations):
        self.gamma = gamma
        panel_1 = Panel("tail_1", c_root, c_tip, s_p, airfoil, n_stations)
        panel_2 = Panel("tail_2", c_root, c_tip, s_p, airfoil, n_stations)
        self.panels = [panel_1, panel_2]
        # tail area seen from above (for the tail area check, step 8d)
        self.S_projected = 2 * panel_1.S_ref * math.cos(gamma)

    def split_load(self, L_t, Y):
        # force on each panel: N_1,2 = L_t/(2 cos gamma) +/- Y/(2 sin gamma)
        pitch_part = L_t / (2 * math.cos(self.gamma))
        yaw_part = Y / (2 * math.sin(self.gamma))
        N_1 = pitch_part + yaw_part
        N_2 = pitch_part - yaw_part
        return N_1, N_2

    def upper_bound_load(self, CL_max, v):
        # biggest possible force on one panel: N_max = CL_max * 0.5*rho*v^2 * S_panel
        q = 0.5 * init.rho * v**2
        return CL_max * q * self.panels[0].S_ref
