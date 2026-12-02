import math

import numpy as np

import initializations as init


class InfeasibleError(ValueError):
    """The configuration cannot fly this flight condition.

    Subclass of ValueError, so existing `except ValueError` still catches it.
    """


def drag_force(m, S, v, polar, rho, load_factor=1.0, CL_max=None):
    """Drag [N] in steady flight. load_factor > 1 in turns.

    Raises InfeasibleError if the required CL is above the usable CL
    (init.CL_usable * CL_max) or above the end of the polar data.
    polar[0] must be sorted ascending and end at CL_max (np.interp requirement).
    """
    CL = 2 * load_factor * m * init.g / (rho * v**2 * S)  # lift = weight * n

    if CL_max is not None and CL > init.CL_usable * CL_max:
        raise InfeasibleError(
            f"CL = {CL:.2f} > {init.CL_usable:.0%} of CL_max = {CL_max:.2f} "
            f"(v = {v:.1f} m/s, n = {load_factor:.2f})"
        )
    if CL > polar[0][-1]:
        # np.interp would silently return the last CD value -> drag too low
        raise InfeasibleError(
            f"CL = {CL:.2f} beyond polar data (max. {polar[0][-1]:.2f}), "
            f"v = {v:.1f} m/s, n = {load_factor:.2f}"
        )
    # CL below the polar range (fast flight) is clamped to the first CD value:
    # slightly conservative, so no error here.
    CD = np.interp(CL, polar[0], polar[1])  # read CD from polar
    return 0.5 * rho * v**2 * S * CD


def turn_load_factor(v, R):
    """Load factor n in a level turn with radius R [m]: n = 1 / cos(bank)."""
    bank = math.atan(v**2 / (init.g * R))
    return 1 / math.cos(bank)


def check_thrust(T_req, v, T_avail):
    """Raise InfeasibleError if the required thrust exceeds the available thrust."""
    if T_avail is None:
        return
    T_max_v = T_avail(v)
    if T_req > T_max_v:
        raise InfeasibleError(
            f"thrust required {T_req:.1f} N > available {T_max_v:.1f} N at v = {v:.1f} m/s"
        )


def battery_current(P, battery):
    """Battery current [A] for power P [W] (battery model, Propulsion lecture).

    U = s * (U0 - R_i * I) and P = U * I  ->  solve the quadratic for I.
    Raises InfeasibleError if the battery cannot deliver P, if the current
    exceeds the continuous C-rating, or if the cell voltage sags below
    init.U_cell_min.
    """
    if battery is None:
        return 0
    s, Q, C = battery[0], battery[1], battery[2]
    I_max = C * Q / 3600  # continuous current limit [A], Q in As
    R_i = (init.k_Ri_1 * C + init.k_Ri_2) / I_max  # cell resistance
    a, b = s * R_i, -s * init.U0_cell

    disc = b**2 - 4 * a * P
    if disc < 0:  # P above the battery's maximum power b^2 / (4a)
        raise InfeasibleError(
            f"battery cannot deliver P = {P:.0f} W (max. {b**2 / (4 * a):.0f} W)"
        )
    I = (-b - math.sqrt(disc)) / (2 * a)  # smaller root = real one

    if I > I_max:
        raise InfeasibleError(f"I = {I:.1f} A > continuous limit {I_max:.1f} A ({C:.0f}C)")
    U_cell = init.U0_cell - R_i * I
    if U_cell < init.U_cell_min:
        raise InfeasibleError(
            f"cell voltage {U_cell:.2f} V < {init.U_cell_min:.2f} V at I = {I:.1f} A"
        )
    return I
