# loads.py
# Step 3: lift per metre L' along the panel
# Step 4: shear force Q and bending moment M_b, starting at the tip and going to the root

from dataclasses import dataclass

import numpy as np


def trapezoid_sum(values, x):
    # integral with trapezoids; x are the station positions (they can have any spacing)
    total = 0.0
    for i in range(len(values) - 1):
        dx = x[i + 1] - x[i]
        total = total + (values[i] + values[i + 1]) / 2 * dx
    return total


def read_lift_file(path, y_is_normalised, half_span):
    # Reads the span distribution that Aero exports from XFLR5. The table looks like:
    #   y-span  Chord  Ai  Cl  PCd  ICd  CmGeom  CmAirf@chord/4  XTrtop  XTrBot  XCP  BM
    # We use column 0 (y-span), column 1 (Chord) and column 3 (Cl).
    #
    # L' = q*c*Cl. q is the same everywhere and we scale L' to F/2 later anyway,
    # so Chord*Cl is enough (it gives the shape of L').
    #
    # Returns y normalised (0 = root, 1 = tip) and the L' shape, for the right wing half.
    file = open(path)
    lines = file.readlines()
    file.close()

    y = []
    L_shape = []
    reading = False
    for line in lines:
        parts = line.replace(",", " ").split()
        if len(parts) > 0 and parts[0] == "y-span":
            reading = True  # the numbers start after this header line
            continue
        if not reading:
            continue
        if len(parts) < 4:
            if len(y) > 0:
                break  # empty line after the numbers = end of the main wing table
            continue
        y_value = float(parts[0])
        chord = float(parts[1])
        Cl = float(parts[3])
        if not y_is_normalised:
            y_value = y_value / half_span  # metres -> normalised
        if y_value > 0:  # XFLR5 gives the whole span, we only use the right half
            y.append(y_value)
            L_shape.append(chord * Cl)

    if len(y) == 0:
        raise ValueError("no 'y-span' table found in " + path)

    # XFLR5 gives the middle of each strip, so the root (0) and the tip (1) are missing.
    # Root: same L' as the first strip. Tip: L' = 0 (the lift goes to zero at the tip).
    if y[0] > 1e-6:
        y.insert(0, 0.0)
        L_shape.insert(0, L_shape[0])
    if y[-1] < 1 - 1e-6:
        if y[-1] < 0.9:
            raise ValueError("lift file: the last y-span is " + str(y[-1]) + ", far from the "
                             "tip (1). Check lift_file_y_normalised and b.")
        y.append(1.0)
        L_shape.append(0.0)
    return y, L_shape


class Tabulated_Lift:
    # Lift distribution from a table: y normalised (0 = root, 1 = tip) and the L' shape.
    # Used with Aero's file, or with the dummy shape from structure_inputs.py.
    # We interpolate it onto the panel stations and scale it so the integral is F/2.
    # (with Aero's file the wing stations are Aero's y values, so nothing is interpolated)

    def __init__(self, y_table, L_table, F):
        self.y_table = y_table  # normalised, 0..1
        self.L_table = L_table  # shape of L', any unit
        self.F = F  # force on the whole surface, this panel carries F/2

    def distribution(self, panel):
        L_prime = np.zeros(panel.n_stations)
        for i in range(panel.n_stations):
            y_norm = panel.eta[i] / panel.s_p  # metres -> 0..1
            L_prime[i] = np.interp(y_norm, self.y_table, self.L_table)

        integral = trapezoid_sum(L_prime, panel.eta)
        for i in range(panel.n_stations):
            L_prime[i] = L_prime[i] * (self.F / 2) / integral
        return L_prime


@dataclass
class Panel_Loads:
    eta: np.ndarray  # stations [m]
    L_prime: np.ndarray  # lift per metre [N/m]
    Q: np.ndarray  # shear force, already times k [N]
    M_b: np.ndarray  # bending moment, already times k [N m]
    L_sum: float  # trapezoid sum of L' [N]
    k: float  # correction factor (F/2)/sum [-]
    eta_cp: float  # where the lift acts on average [m]


class Beam_Integrator:
    # step 4: Q and M_b from the tip (Q = M_b = 0) to the root, with trapezoids

    def __init__(self, F_half):
        self.F_half = F_half  # force this panel has to carry [N]

    def integrate(self, panel, L_prime):
        n = panel.n_stations
        Q = np.zeros(n)
        M_b = np.zeros(n)

        # step 3 sum check: the integral of L' should be F/2
        L_sum = trapezoid_sum(L_prime, panel.eta)

        # if there is no load at all (e.g. L_t = Y = 0) we are done
        if L_sum == 0:
            return Panel_Loads(panel.eta, L_prime, Q, M_b, 0.0, 1.0, 0.0)

        # go from the tip (i = n-1) to the root (i = 0)
        for i in range(n - 2, -1, -1):
            dy = panel.eta[i + 1] - panel.eta[i]  # length of this piece
            Q[i] = Q[i + 1] + dy * (L_prime[i] + L_prime[i + 1]) / 2
            M_b[i] = M_b[i + 1] + dy * (Q[i] + Q[i + 1]) / 2

        # correction factor k, applied to Q and M_b
        k = self.F_half / L_sum
        for i in range(n):
            Q[i] = Q[i] * k
            M_b[i] = M_b[i] * k

        # centroid of L' along the panel (needed for the boom torque, step 8c)
        eta_times_L = np.zeros(n)
        for i in range(n):
            eta_times_L[i] = panel.eta[i] * L_prime[i]
        eta_cp = trapezoid_sum(eta_times_L, panel.eta) / L_sum

        return Panel_Loads(panel.eta, L_prime, Q, M_b, L_sum, k, eta_cp)
