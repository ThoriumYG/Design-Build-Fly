"""
mission_sim.py

Simulates the mission for a given configuration and returns T_mission.

1. Takeoff
1b. Max-speed check: level flight at max_velocity (>= 25 m/s, RFP) must be possible
1c. Structure check: structures.structure_feasible (spar, tip twist, RFP part
    positions, span) must pass
2a. Take the next v_cruise from design_variables["cruise_speed"]; skip it if it
    is below v_stall + 3 m/s (RFP: every flight speed >= v_stall + 3 m/s)
2b. Climb + 4 cruise laps with v_cruise
3. Mission -> Loop until 70% of capacity used
4a. Store T_mission for current cruise speed.
4b. If not iterated through all v_cruise, continue with next at 2b.
5. Pick best cruise speed for current config (= max T_mission).
6. Return T_mission.

Cruise speeds below v_stall + init.dv_stall_margin, and cruise speeds the
aircraft cannot fly (CL, thrust or battery limits), are skipped.
If no cruise speed is feasible, or the max-speed or structure check fails,
T_mission = 0 (so the score is 0).
If take-off fails, d_to = inf.
"""

import math

import initializations as init
from aerodynamics import aerodynamics
from performance import mission_phases as phases
from performance.helpers import InfeasibleError
from propulsion import propulsion
from structure import structures


def mission_sim(design_variables, verbose=False):
    """Simulate the whole mission and return (T_mission [s], d_to [m])."""
    dv = design_variables

    # Inputs from the team files
    structure = structures.structure_result(dv)  # mass loop, checks (computed once)
    m = structure.mass  # = structures.aircraft_mass(dv)
    S = aerodynamics.wing_area(dv)
    CL_max = aerodynamics.CL_max(dv)
    polar = aerodynamics.CLCD_polar(dv)
    T_max = propulsion.max_thrust(dv)
    battery = propulsion.battery(dv)
    v_cruise = dv["cruise_speed"]  # array of cruise speeds to try [m/s]
    v_stall = aerodynamics.stall_speed(m, S, CL_max)
    v_cruise_min = v_stall + init.dv_stall_margin  # RFP: v >= v_stall + 3 m/s

    def power(T, v):  # battery power [W] for thrust T at speed v
        return propulsion.battery_power_over_thrust(dv, T, v)

    def thrust_available(v):  # max. thrust [N] at airspeed v
        # Placeholder: static thrust at every speed (optimistic).
        # Replace with T(v) once the team has decided on point 2.
        return T_max

    # Mission
    charge_budget = init.battery_use * battery[1]  # 70 % of capacity [A s]

    # Takeoff
    try:
        t_to, d_to, q_to = phases.takeoff(m, S, CL_max, T_max, polar, battery, power)
    except InfeasibleError as err:
        if verbose:
            print(f"take-off not possible: {err}")
        return 0.0, math.inf

    # Max-speed check (RFP: maximum level-flight speed >= 25 m/s)
    v_max = max(float(dv.get("max_velocity", init.v_max_min)), init.v_max_min)
    try:
        T_vmax = phases.max_speed(
            m, S, v_max, polar, battery, power, CL_max=CL_max, T_avail=thrust_available
        )
    except InfeasibleError as err:
        if verbose:
            print(f"max speed {v_max:g} m/s not reachable: {err}")
        return 0.0, d_to
    if verbose:
        print(f"max speed {v_max:g} m/s ok: thrust required {T_vmax:.1f} N")

    # Structure check (= structures.structure_feasible): spar strength, rod length,
    # tip twist, battery and gear positions, span
    failed = structure.failed_checks()
    if failed:
        if verbose:
            print("structure not feasible: " + "; ".join(failed))
        return 0.0, d_to

    # Loop through all cruise speeds
    best = None  # (T_mission, v_cruise, phase results)
    for v_c in v_cruise:
        if v_c < v_cruise_min:
            if verbose:
                print(
                    f"v_cruise = {v_c} m/s not allowed: below v_stall + "
                    f"{init.dv_stall_margin:g} m/s = {v_cruise_min:.1f} m/s"
                )
            continue
        try:
            t_cl, q_cl = phases.climb(
                m, S, v_c, polar, battery, power, CL_max=CL_max, T_avail=thrust_available
            )
            t_cr, q_cr = phases.cruise(
                m, S, v_c, polar, battery, power, CL_max=CL_max, T_avail=thrust_available
            )
            charge_left = charge_budget - (q_to + q_cl + q_cr)
            if charge_left <= 0:
                raise InfeasibleError(
                    f"{init.battery_use:.0%} of capacity used before recon starts"
                )
            t_re, q_re = phases.recon(
                m, S, charge_left, polar, battery, power,
                CL_max=CL_max, T_avail=thrust_available,
            )
        except InfeasibleError as err:
            if verbose:
                print(f"v_cruise = {v_c} m/s not feasible: {err}")
            continue

        # Store highest mission time, its cruise velocity and its phase results
        if best is None or t_re > best[0]:
            phase_results = [
                ("take-off", t_to, q_to),
                ("climb", t_cl, q_cl),
                ("cruise", t_cr, q_cr),
                ("recon", t_re, q_re),
            ]
            best = (t_re, v_c, phase_results)

    if best is None:
        if verbose:
            print("No feasible cruise speed -> design not valid.")
        return 0.0, d_to

    max_T_mission, v_cruise_max_T, phase_results = best

    if verbose:
        print(f"{'phase':<10}{'time [s]':>10}{'charge [mAh]':>14}")
        for name, t, q in phase_results:
            print(f"{name:<10}{t:10.1f}{q / 3.6:14.0f}")
        print(
            f"T_mission = {max_T_mission:.0f} s ({max_T_mission / 60:.1f} min) "
            f"at v_cruise = {v_cruise_max_T} m/s"
        )

    return max_T_mission, d_to


# Test run with the placeholder values of the team files
if __name__ == "__main__":
    from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN

    aerodynamics.configure(AERO_SETTINGS)
    mission_sim(BASELINE_DESIGN, verbose=True)
