"""
Inputs:
- Aircraft Mass
- CL_max
- Wing Area
- Max Thrust
- t_mission
- cost
Output:
- Score
"""

import numpy as np

import initializations as init
from performance import mission_sim as msim
from propulsion import propulsion
from structure import structures

"""
def calc_d_to(m, cl_max, wing_area, max_thrust, cd_0, AR):
    W = m * init.g
    cl_to = (1 / c ** 2) * cl_max
    # Takeoff acceleration distance formula from Aircraft Design Basics
    d_to = (c ** 2 * (W / wing_area)) / (init.rho * init.g 
                                         * (cl_max * (max_thrust / W - mu_f)
                                            - (c ** 2 / 2) * (cd_0 + (cl_to ** 2) / (3 * np.pi * AR * e) - mu_f * cl_to)
                                            )
                                        )
    # Simplified formula
    # d_to = (c ** 2 * (W / wing_area)) / (init.rho * init.g * cl_max * (max_thrust / W))
    print(f"d_to = {d_to:.3f} m")
    return d_to
"""


def aircraft_cost(design_variables):
    """Total aircraft cost cost_AC [EUR] (RFP p. 8, eq. 6):
    printing cost + printing penalty cost (Structures)
    + component costs: bought parts (Propulsion) + CFRP spar caps (Structures)."""
    dv = design_variables
    return (
        structures.printing_cost(dv)
        + propulsion.total_component_cost(dv)
        + structures.spar_cap_cost(dv)
    )


def calc_score(t_mission, cost, v_stall, d_to, verbose=False):
    """Fly-off score f_TO * f_stall * P_mission (RFP section 5, eq. 7-9).
    t_mission [s], cost = cost_AC [EUR], v_stall [m/s], d_to [m]."""
    f_stall = 1 / (1 + np.exp(init.k_stall * (v_stall - init.v_stall_ref)))
    f_to = 1 / (1 + np.exp(d_to - init.d_TO_ref))

    p_mission = init.k_mission * t_mission / cost
    score = p_mission * f_to * f_stall

    if verbose:
        print(f"f_stall = {f_stall}")
        print(f"f_to = {f_to}")
        print(f"Mission points (without knockdown factors) = {p_mission}")
        print(f"Mission points (knockdown factors included) = {score}")
    return score


# Test run of the baseline design with the current team functions
if __name__ == "__main__":
    from aerodynamics import aerodynamics
    from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN

    aerodynamics.configure(AERO_SETTINGS)
    dv = BASELINE_DESIGN
    T_mission, d_to = msim.mission_sim(dv, verbose=True)
    cost = aircraft_cost(dv)
    m = structures.aircraft_mass(dv)
    v_stall = aerodynamics.stall_speed(m, aerodynamics.wing_area(dv), aerodynamics.CL_max(dv))
    print(f"cost_AC = {cost:.2f} EUR, v_stall = {v_stall:.2f} m/s, d_to = {d_to:.1f} m")
    calc_score(T_mission, cost, v_stall, d_to, verbose=True)
