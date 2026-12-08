# geometry.py
# Step 1: chord, cross section and spar height at every station of a panel
# Step 2: volume, wetted area and planform area of the panel

import numpy as np

import initializations as init


def superellipse_chord(root_chord, taper_ratio, ellipticity):
    """Chord as a function of eta_norm (0 = root, 1 = tip).
    Same formula as Aero (wing_creation.Wing.chord): ellipticity 1 = straight taper,
    2 = ellipse."""
    n = ellipticity
    taper = max(0.05, taper_ratio)  # Aero never goes below 0.05 either

    def chord(eta_norm):
        return root_chord * (1.0 - eta_norm**n * (1.0 - taper**n)) ** (1.0 / n)

    return chord


class Panel:
    """One wing half or one V-tail panel (spar at 25 % chord, no sweep).
    stations: positions along the panel, from the root (0) to the tip (length) [m]."""

    def __init__(self, name, length, airfoil, chord, stations):
        self.name = name
        self.length = length
        self.airfoil = airfoil
        self.eta = np.asarray(stations, dtype=float)

        # step 1: values at every station
        self.chord = chord(self.eta / length)
        self.section_area = airfoil.area * self.chord**2
        self.section_perimeter = airfoil.perimeter * self.chord
        # spar height = spar depth - 2 shells (each 2*t_shell) - one rod diameter
        height = airfoil.thickness_25 * self.chord - 4 * init.t_shell - init.d_CFRP_rod
        # where the spar does not fit (thin tip) we go on with 0.1 mm, so a sweep of the
        # other teams still gets a result, and mark the panel as too thin (not feasible)
        self.too_thin = bool(np.any(height <= 0))
        self.spar_height = np.where(height <= 0, 0.1e-3, height)

        # step 2: every piece between two stations is a frustum (volume) and a trapeze (area)
        dy = np.diff(self.eta)
        a1, a2 = self.section_area[:-1], self.section_area[1:]
        self.volume_pieces = dy / 3 * (a1 + a2 + np.sqrt(a1 * a2))
        self.wetted_pieces = dy * (self.section_perimeter[:-1] + self.section_perimeter[1:]) / 2
        self.volume = self.volume_pieces.sum()
        self.wetted_area = self.wetted_pieces.sum()
        self.planform_area = np.trapezoid(self.chord, self.eta)
