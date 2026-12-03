"""
mission_phases.py

Calculates mission phases and charge consumed during.

All phases raise helpers.InfeasibleError if the configuration cannot fly them
(CL too high, not enough thrust, battery current/voltage limits).
The checks for CL and thrust are only active if CL_max / T_avail are passed.
"""

import math

import numpy as np

import initializations as init
from performance import helpers
from performance.helpers import InfeasibleError


def takeoff(
    m,
    S,
    CL_max,
    T_static,
    polar,
    battery,
    power,
    mu=0.08,
    CL_roll=0.3,
    dCD_gear=0.0,
    t_max=60.0,
):
    """Ground roll at full throttle until lift-off speed (1.2 * v_stall).
    Returns roll time [s], roll distance [m], consumed charge [As]."""
    g = init.g
    rho = init.rho
    v_lo = 1.2 * math.sqrt(2 * m * g / (rho * S * CL_max))  # 1.2*v_stall (conservative)

    if polar is not None:
        CD_roll = np.interp(CL_roll, polar[0], polar[1]) + dCD_gear
    else:
        cd_0 = 0.03
        k_ground = 3
        AR = 10
        e = 0.85
        CD_roll = cd_0 + CL_roll**2 / (k_ground * np.pi * AR * e)

    s = v = t = Q = 0.0
    dt = 0.01
    while v < v_lo:
        T = T_static  # optional: T(v) from propeller data OR T = T_static * (1 - v / v_lo)
        q = 0.5 * rho * v**2 * S
        D = q * CD_roll
        L = q * CL_roll
        a = (T - D - mu * max(m * g - L, 0.0)) / m

        # also checks battery power, current and voltage limits
        Q += helpers.battery_current(power(T, v), battery) * dt

        v += a * dt
        s += v * dt
        t += dt
        if t > t_max or a <= 0 and v < v_lo:
            raise InfeasibleError("Insufficient thrust for take-off.")

    return t, s, Q


def max_speed(m, S, v, polar, battery, power, CL_max=None, T_avail=None):
    """Steady level flight at speed v (RFP: the maximum speed must be at least
    25 m/s). Thrust = drag must be available at v, and the battery must deliver
    the power (current and voltage limits). Returns the required thrust [N]."""
    thrust = helpers.drag_force(m, S, v, polar, init.rho, CL_max=CL_max)
    helpers.check_thrust(thrust, v, T_avail)
    helpers.battery_current(power(thrust, v), battery)
    return thrust


def climb(m, S, v, polar, battery, power, CL_max=None, T_avail=None):
    """Climb to 70 m with 2 m/s vertical speed: thrust = drag + weight * sin(angle)."""
    angle = math.asin(init.vz_climb / v)
    # in the climb L = W * cos(angle) -> load factor cos(angle)
    drag = helpers.drag_force(
        m, S, v, polar, init.rho, load_factor=math.cos(angle), CL_max=CL_max
    )
    thrust = drag + m * init.g * math.sin(angle)  # additional thrust to compensate climb
    helpers.check_thrust(thrust, v, T_avail)

    t = init.h_cruise / init.vz_climb  # 70 m / 2 m/s = 35 s
    I = helpers.battery_current(power(thrust, v), battery)
    Q = I * t
    return t, Q


def pattern_lap(m, S, v, straight, radius, polar, battery, power, CL_max=None, T_avail=None):
    """One lap (2 straights + 2 half circles): returns (time, charge)."""
    # straights
    t_straight = 2 * straight / v
    T_straight = helpers.drag_force(m, S, v, polar, init.rho, CL_max=CL_max)
    helpers.check_thrust(T_straight, v, T_avail)
    I_straight = helpers.battery_current(power(T_straight, v), battery)

    # turns: more lift needed -> more drag (this is where CL_max usually bites)
    n = helpers.turn_load_factor(v, radius)
    t_turn = 2 * math.pi * radius / v
    T_turn = helpers.drag_force(m, S, v, polar, init.rho, n, CL_max=CL_max)
    helpers.check_thrust(T_turn, v, T_avail)
    I_turn = helpers.battery_current(power(T_turn, v), battery)

    t = t_straight + t_turn
    Q = I_straight * t_straight + I_turn * t_turn
    return t, Q


def cruise(m, S, v, polar, battery, power, CL_max=None, T_avail=None):
    """4 laps of the cruise pattern (4 * 891 m = 3564 m, RFP: approx. 3570 m)."""
    t_lap, q_lap = pattern_lap(
        m, S, v, init.l_cruise_straight, init.r_cruise_turn, polar, battery, power,
        CL_max=CL_max, T_avail=T_avail,
    )
    t = init.n_laps * t_lap
    Q = init.n_laps * q_lap
    return t, Q


def recon(m, S, charge_left, polar, battery, power, CL_max=None, T_avail=None):
    """Fly the recon pattern at 20 m/s until the remaining charge is used."""
    if charge_left <= 0:
        raise InfeasibleError("no charge left for recon")
    t_lap, q_lap = pattern_lap(
        m, S, init.v_recon, init.l_recon_straight, init.r_recon_turn, polar, battery, power,
        CL_max=CL_max, T_avail=T_avail,
    )
    t = charge_left / (q_lap / t_lap)  # remaining charge / average current
    return t, charge_left
