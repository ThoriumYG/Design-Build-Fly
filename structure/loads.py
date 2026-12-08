# loads.py
# Step 3: lift per metre along a panel
# Step 4: shear force and bending moment, integrated from the tip to the root

import math

import numpy as np


def elliptic_lift_shape(n=201):
    """Elliptic lift shape, y normalised (0 = root, 1 = tip). Only the shape matters,
    PanelLoads scales it to the right force."""
    y = np.linspace(0, 1, n)
    return y, np.sqrt(1 - y**2)


def read_lift_file(path, y_is_normalised, half_span):
    """Lift shape from Aero's XFLR5 span table (columns y-span, Chord, Ai, Cl, ...),
    with or without the header lines. Shape = Chord*Cl.
    Returns y normalised (0..1) and the shape, for the right wing half."""
    y, shape = [], []
    with open(path) as file:
        for line in file:
            numbers = to_numbers(line.replace(",", " ").split())
            if numbers is not None and len(numbers) >= 4:
                y_value = numbers[0] if y_is_normalised else numbers[0] / half_span
                if y_value > 0:  # XFLR5 gives the whole span, we use the right half
                    y.append(y_value)
                    shape.append(numbers[1] * numbers[3])
            elif y:
                break  # first line that is not numbers after the table = end of the wing table
    if not y:
        raise ValueError("no table with y-span, Chord, Ai, Cl found in " + path)
    if any(b <= a for a, b in zip(y, y[1:])) or y[-1] < 0.9:
        raise ValueError("lift file: y must increase up to the tip (y = 1). "
                         "Check lift_file_y_normalised and the wing span.")
    # XFLR5 gives the middle of each strip: add the root (same L') and the tip (L' = 0)
    return np.array([0.0] + y + [1.0]), np.array([shape[0]] + shape + [0.0])


def to_numbers(parts):
    # the words of one line as numbers, or None if one of them is not a number
    try:
        return [float(part) for part in parts]
    except ValueError:
        return None


def tail_panel_forces(tail_lift, side_force, angle):
    """Force on each V-tail panel: N = L_t/(2 cos gamma) +/- Y/(2 sin gamma) [N]."""
    pitch_part = tail_lift / (2 * math.cos(angle))
    yaw_part = side_force / (2 * math.sin(angle))
    return [pitch_part + yaw_part, pitch_part - yaw_part]


def integrate_from_tip(values, eta):
    """Integral of `values` from every station to the tip (trapezoids)."""
    result = np.zeros(len(eta))
    for i in range(len(eta) - 2, -1, -1):
        result[i] = result[i + 1] + (eta[i + 1] - eta[i]) * (values[i] + values[i + 1]) / 2
    return result


class PanelLoads:
    """Lift per metre, shear force and bending moment along a panel that carries `force` [N].
    Index 0 = root, the last index = tip (where shear force and moment are 0)."""

    def __init__(self, panel, y_shape, lift_shape, force):
        shape = np.interp(panel.eta / panel.length, y_shape, lift_shape)
        self.lift_per_m = shape * force / np.trapezoid(shape, panel.eta)  # integral = force
        self.shear_force = integrate_from_tip(self.lift_per_m, panel.eta)
        self.bending_moment = integrate_from_tip(self.shear_force, panel.eta)
