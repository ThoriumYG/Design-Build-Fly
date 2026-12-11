# propulsion.py
"""
=============================================================================
 PROPULSION TEMPLATE  (TUM Design/Build/Fly WS 2026/27)
=============================================================================

HOW THIS FILE WORKS
-------------------
Part A  OUTPUTS       Functions the other teams call. Keep NAME, ARGUMENT,
                      RETURN TYPE and UNIT exactly as they are. Replace the
                      PLACEHOLDER body with a call to your calculation steps.
Part B  STEPS         The calculations you need, with the lecture equation in
                      each docstring (Propulsion input presentation).
                      Simple equations are already written; "TODO" is yours.

Component chain (lecture):  battery -> ESC -> motor -> propeller
    P_el (battery)  ->  P_el (motor)  ->  P_mech (shaft)  ->  T * v (flight)

WHAT WE NEED FROM OTHER TEAMS
-----------------------------
  nothing for now: the thrust demand T and the airspeed v come as arguments
  from Performance.

WHAT WE GIVE TO OTHER TEAMS (Part A)
------------------------------------
  max_thrust, battery_power_over_thrust, battery   -> Performance
  propulsion_weight                                -> Structures
  total_component_cost                             -> Performance (score)
  (bought parts except the spar caps, which Structures prices, see
  structures.spar_cap_cost)

Components may only be chosen from the RFP tables (init.propellers,
init.motors, init.batteries). Units: SI (N, m/s, W, V, A, rad/s).
"""

import math
from scipy.optimize import brentq
import initializations as init
import numpy as np
import pandas as pd


# ============================================================================
# PART A - OUTPUTS (other teams call these)
# ============================================================================
def max_thrust(design_variables):
    """Thrust at full throttle, standing still (v = 0)  [N].
    Used by: Performance (take-off at full thrust, climb + 25 m/s checks).
    Status: Updated by propulsion team on 08.12.2026. Later: propeller_thrust() at max rpm."""
    battery = design_variables["battery"] # 3S_2200_20C
    motor = design_variables["motor"] # A30-28S
    propeller = design_variables["propeller"] # APC_9x6
    
    ESC_theta = 1.0
    C_t_max = 0.115 # Thrust coefficient value at J=0 for max_rpm
    C_p_max = 0.05

    s, Q_battery, C_rate, battery_mass, battery_price = init.batteries[battery] # (3, 7920.0, 20, 0.167, 23.0)
    motor_mass, motor_price, K_v, R_i, I0 = init.motors[motor] # (0.083, 76.0, 1140, 0.068, 1.1)
    propeller_diameter_m, _, propeller_mass, propeller_price = init.propellers[propeller] # (9 * 0.0254, 6.0 * 0.0254, 0.019, 4.0)
    
    I_battery = brentq(power_balance, 1.3, 60.0, args = (ESC_theta, K_v, R_i, I0, C_t_max, C_p_max, propeller_diameter_m, Q_battery, C_rate, s)) # Real stable current 
    
    U_esc, I_esc, U_bat, eta_esc, P_esc = battery_to_ESC(I_battery, ESC_theta, Q_battery, C_rate, s) 
    max_rpm = max_rpm_calculation(K_v, U_esc, I_esc, R_i)
    
    T_max = propeller_thrust(C_t_max, max_rpm, propeller_diameter_m)
    return T_max


def battery_power_over_thrust(design_variables, T, v):
    """Electrical power the battery must deliver for thrust T [N] at airspeed
    v [m/s]. Returns float [W]. Used by: Performance in every phase.
    Status: PLACEHOLDER P = T v / 0.60 (constant powertrain efficiency).
    Later: solve the chain propeller -> motor -> ESC for this T and v, see the
    work-in-progress version battery_power_over_thrust_wip below."""
    powertrain_efficiency_placeholder = 0.60  # Miro note: constant for now (lecture 50-70 %)
    return T * v / powertrain_efficiency_placeholder


def battery_power_over_thrust_wip(design_variables, T, v):
    """WORK IN PROGRESS (Aleksei, PR #5) - not used by the mission yet.
    Moved here unchanged on 11.12.2026 so the mission runs again with the
    placeholder above. Open points before it can replace it:
      - the xlsx file is not in the repo and is read from the current folder
      - T (the requested thrust) is overwritten, so an array is returned
      - n*2, D*4, n*3, D*5 should be n**2, D**4, n**3, D**5
      - propeller diameter and file are fixed to the APC 9x7.5
      - the file is read on every call (thousands of times per mission)
    Original docstring:
    Electrical power the battery must deliver for thrust T [N] at airspeed
    v [m/s]. Returns float [W]. Used by: Performance in every phase."""
    XLSX = "APC_9x7.5_CT_CP_to_10000RPM.xlsx"
    D = 0.2286      # propeller diameter [m] (9 in)
    RHO = 1.225     # air density [kg/m^3]

    # 1) Read static C_T / C_P table (2000 ... 10000 RPM, step 500)
    df = pd.read_excel(XLSX, sheet_name="Static_Extrapolated", nrows=17)
    rpm_tab = df["RPM [1/min]"].to_numpy()
    ct_tab = df["C_T fit [-]"].to_numpy()
    cp_tab = df["C_P fit [-]"].to_numpy()

    # 2) Our RPM interval: 2000 ... 10000
    rpm = np.arange(2000, 10001, 100)

    # 3) Interpolate C_T, C_P at each RPM
    ct = np.interp(rpm, rpm_tab, ct_tab)
    cp = np.interp(rpm, rpm_tab, cp_tab)

    # 4) Thrust, power, torque (static, V = 0)
    
    n = rpm / 60.0                      # [rev/s]
    J= v * 60 / (n*D)                  # Find J 
    T = ct * RHO * n*2 * D*4          # thrust [N]
    P = cp * RHO * n*3 * D*5          # shaft power [W]
    Q = P / (2 * np.pi * n)             # torque [N*m]

    eta_prop = ct * J / cp

    powertrain_efficiency_placeholder = 0.60  # Miro note: constant for now (lecture 50-70 %)
    # Add motor efficiency
    # Add ESC efficiency
    return T * v / powertrain_efficiency_placeholder


def battery(design_variables):
    """Selected battery: tuple (s, Q_batt [A s], C_rate [1/h], mass [kg], cost [EUR]),
    same format as init.batteries. Used by: Performance (70 % charge budget)."""
    return init.batteries[design_variables.get("battery", "3S_2200_20C")]


def propulsion_weight(design_variables):
    """Mass of motor + propeller + battery + ESC  [kg].  Used by: Structures."""
    m_motor = init.motors[design_variables.get("motor", "A30-22S")][0]
    m_prop = init.propellers[design_variables.get("propeller", "APC_9x6")][2]
    m_batt = battery(design_variables)[3]
    m_esc = init.fixed_components["esc"][1]
    return m_motor + m_prop + m_batt + m_esc


def total_component_cost(design_variables):
    """Price of the bought components [EUR] (RFP tables 1 and 2):
    fixed RFP parts (incl. ESC) + motor + propeller + battery + landing gear
    (main gear, adaptors, wheels, nose gear wire).
    NOT included (score_calculation.aircraft_cost adds them):
      printing cost + penalty  -> structures.printing_cost()
      CFRP spar caps           -> structures.spar_cap_cost()"""
    dv = design_variables
    cost = sum(part[2] for part in init.fixed_components.values())
    cost += init.motors[dv.get("motor", "A30-22S")][1]
    cost += init.propellers[dv.get("propeller", "APC_9x6")][3]
    cost += battery(dv)[4]
    cost += landing_gear_cost(dv)
    return cost


def landing_gear_cost(design_variables):
    """Main gear + main and nose gear adaptor + wheels + nose gear wire [EUR]."""
    dv = design_variables
    cost = init.main_gears[dv.get("main_gear", "190x95")][3]
    cost += init.main_gear_adaptor[1] + init.nose_gear_adaptor[1]
    cost += dv.get("n_wheels", 3) * init.wheel[1]
    cost += dv.get("nose_gear_length", 0.15) * init.cost_per_l_nose_gear
    return cost


# ============================================================================
# PART B - CALCULATION STEPS
# ============================================================================
# --- step 1: propeller ----------------------------------------------------------
def advance_ratio(v, n, D):
    """J = v / (n * D)  [-]; n in revolutions per second, D diameter [m]."""
    return v / (n * D)


def propeller_coefficients(propeller_name, J):
    """CT(J) and CP(J) of the chosen APC propeller, from measured data
    (UIUC propeller database).  TODO."""
    raise NotImplementedError("Propulsion: CT/CP data")


def propeller_thrust(CT, n, D, rho=init.rho):
    """T = CT * rho * (n / 60)^2 * D^4  [N]."""
    Thrust = CT * rho * (n/60)**2 * D**4
    return Thrust


def propeller_torque(CP, n, D, rho=init.rho):
    """Q = CP * rho * n^2 * D^5 / (2 pi)  [N m]."""
    return CP * rho * n**2 * D**5 / (2 * math.pi)


def propeller_efficiency(CT, CP, J):
    """eta_prop = T v / P = CT * J / CP  [-]."""
    return CT * J / CP


# --- step 2: motor (4 constants: KV, R_i, I0, U0 from the data sheet) --------
def motor_current(Q_tq, KV, I0):
    """I = Q * KV + I0  [A]  (Drela first-order model; KV in rad/(s V))."""
    return Q_tq * KV + I0


def motor_voltage(omega, I, KV, R_i):
    """U = omega / KV + I * R_i  [V]  (back-EMF + resistive loss)."""
    return omega / KV + I * R_i


# --- step 3: ESC ------------------------------------------------------------------
def esc_efficiency(U_out, U_in):
    """eta_ESC = 0.75 + 0.2 * theta,  theta = U_out / U_in <= 1  [-]."""
    theta = min(U_out / U_in, 1.0)
    return init.eta_ESC_a + init.eta_ESC_b * theta


# --- step 4: battery -----------------------------------------------------------------
def battery_voltage(battery_data, I):
    """U = s * (U0 - R_i,cell * I),  R_i,cell = (3.367e-3 C + 0.4097) / (C Q[Ah])  [V]."""
    s, Q, C = battery_data[0], battery_data[1], battery_data[2]
    R_i_cell = (init.k_Ri_1 * C + init.k_Ri_2) / (C * Q / 3600)
    return s * (init.U0_cell - R_i_cell * I)


def battery_to_ESC(I_battery, theta_ESC, Q, C, s=3):
    U0 = s * 3.7  # Starting voltage of the battery
    Q_Ah = Q / 3600 # Q here is assumed to be in [Ah, not As, like in the input]
    R_internal_cell = (3.367e-3*C + 0.4097)/(C*Q_Ah) # Q here is assumed to be in [Ah, not As, like in the input]. Used from propulsion slides.
    R_batt = s * R_internal_cell  # Total resistance of the battery

    # Battery voltage under load
    U_battery = U0 - I_battery * R_batt
    if U_battery <= 0:
        raise ValueError("Battery voltage collapsed under excessive current")
    P_battery = U_battery * I_battery

    # outputs
    eta_ESC = 0.75 + 0.2 * theta_ESC
    U_ESC_out = theta_ESC * U_battery
    P_ESC_out = P_battery * eta_ESC
    I_ESC_out = P_ESC_out / U_ESC_out

    return U_ESC_out, I_ESC_out, U_battery, eta_ESC, P_ESC_out


def max_rpm_calculation(K_v, U_ESC_out, I_ESC_out, R_i):
    #Every motor has its limit number of rotations, calculated by K_v * U_ESC_out. U_ESC_out depends on the current required for the propeller
    RPM_max_real = K_v * (U_ESC_out - I_ESC_out * R_i) # Max RPM with propeller installed, that required the current I
    return RPM_max_real


def propeller_power(Cp, n, D, rho=init.rho):
    """Q = CP * rho * (n/60)^3 * D^5"""
    Power = Cp * rho * (n/60)**3 * D**5
    return Power


def power_balance(I_battery, theta_ESC, K_v, R_m, I_idle, C_t, C_p, diameter_of_propeller_m, Q, C, s):
    U_esc, I_esc, U_bat, eta_esc, P_esc = battery_to_ESC(I_battery, theta_ESC, Q, C, s) # 1 stays for full throttle
    max_rpm = max_rpm_calculation(K_v, U_esc, I_esc, R_m)
    P_prop = propeller_power(C_p, max_rpm, diameter_of_propeller_m)
    P_shaft = (U_esc - I_esc * R_m) * (I_esc - I_idle)
    return P_shaft - P_prop 