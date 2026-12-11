# sizing.py
# Step 5: spar caps made of 1 mm CFRP rods
# Step 6: spar web (2 walls of PETG, fixed thickness, only checked)

import math

import numpy as np

import initializations as init


def safety_margin(capacity, load):
    """MS = capacity/load - 1 at every station (NaN where there is no load)."""
    margin = np.full(len(load), np.nan)
    loaded = load > 0
    margin[loaded] = capacity[loaded] / load[loaded] - 1
    return margin


def smallest_margin(margin):
    """Smallest margin of safety, stations without load (NaN) skipped."""
    values = margin[~np.isnan(margin)]
    return values.min() if len(values) else math.inf


class SparCaps:
    """Rods per cap along one panel, and the length of every rod in ONE cap."""

    def __init__(self, panel, loads, rod_strength, rod_extension):
        rod_area = math.pi / 4 * init.d_CFRP_rod**2
        moment_per_rod = rod_area * rod_strength * panel.spar_height  # M_rod = A*sigma*h
        moment = np.abs(loads.bending_moment)

        self.rods_needed = moment / moment_per_rod
        rods = np.maximum(np.ceil(self.rods_needed - 1e-9), 1)  # round up, at least 1 rod
        self.rods = np.maximum.accumulate(rods[::-1])[::-1].astype(int)  # never more toward the tip
        self.margin = safety_margin(self.rods * moment_per_rod, moment)

        # rod 1 goes to the tip, rod k ends where rods_needed = k-1 (plus the extension)
        self.rod_lengths = [panel.length]
        for k in range(2, self.rods[0] + 1):
            end = position_where(panel.eta, self.rods_needed, k - 1) + rod_extension
            self.rod_lengths.append(min(end, panel.length))


def position_where(eta, values, level):
    # from the tip: the first station where values >= level, then interpolate to values = level
    for i in range(len(eta) - 2, -1, -1):
        if values[i] >= level:
            fraction = (values[i] - level) / (values[i] - values[i + 1])
            return eta[i] + fraction * (eta[i + 1] - eta[i])
    return 0.0


class SparWeb:
    """Spar web of 2 walls (thickness 2*t_shell). Shear stress tau = 1.5*Q/(t*h)."""

    def __init__(self, panel, loads, shear_strength):
        self.thickness = 2 * init.t_shell
        self.shear_stress = 1.5 * np.abs(loads.shear_force) / (self.thickness * panel.spar_height)
        self.margin = safety_margin(np.full(len(panel.eta), shear_strength), self.shear_stress)
        self.volume = np.trapezoid(self.thickness * panel.spar_height, panel.eta)
