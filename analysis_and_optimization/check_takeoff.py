"""
check_takeoff.py

Prints the take-off inputs and result for the baseline design, to check
whether the take-off distance is plausible.

Run from the repo root:
    python -m analysis_and_optimization.check_takeoff
"""

import math

import initializations as init
from aerodynamics import aerodynamics as aero
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from performance import mission_phases as phases
from propulsion import propulsion
from structure import structures


def main(dv=BASELINE_DESIGN):
    aero.configure(AERO_SETTINGS)

    m = structures.aircraft_mass(dv)
    S = aero.wing_area(dv)
    CL_max = aero.CL_max(dv)
    CL, CD = aero.CLCD_polar(dv)
    T_max = propulsion.max_thrust(dv)
    v_stall = aero.stall_speed(m, S, CL_max)
    v_lo = 1.2 * v_stall

    print(f"mass m          = {m:.2f} kg   (W = {m * init.g:.1f} N)")
    print(f"wing area S     = {S:.4f} m^2  (AR = {aero.get_model(dv).AR:.1f})")
    print(f"CL_max          = {CL_max:.2f}")
    print(f"v_stall / v_lo  = {v_stall:.1f} / {v_lo:.1f} m/s")
    print(f"T_max           = {T_max:.1f} N  (T/W = {T_max / (m * init.g):.2f})")
    print(f"CD_min          = {CD.min():.4f}   (L/D)max = {(CL / CD).max():.1f}")

    def power(T, v):
        return propulsion.battery_power_over_thrust(dv, T, v)

    t_to, d_to, _ = phases.takeoff(
        m, S, CL_max, T_max, (CL, CD), propulsion.battery(dv), power
    )
    print(f"take-off        = {d_to:.1f} m in {t_to:.1f} s")


if __name__ == "__main__":
    main()
