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
import json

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
    battery = design_variables["battery"] # "3S_2200_20C"
    motor = design_variables["motor"] # "A30-28S"
    propeller = design_variables["propeller"] # "APC_9x6"
    propeller_name_json = f"{propeller}.json" # "APC_9x6.json"
    
    s, Q_battery, C_rate, battery_mass, battery_price = init.batteries[battery] # (3, 7920.0, 20, 0.167, 23.0)
    motor_mass, motor_price, K_v, R_i, I0 = init.motors[motor] # (0.083, 76.0, 1140, 0.068, 1.1)
    propeller_diameter_m, _, propeller_mass, propeller_price = init.propellers[propeller] # (9 * 0.0254, 6.0 * 0.0254, 0.019, 4.0)
    rho = init.rho
    SoC = 0.3 # O.3 fixed for reference, feel free to change the value you prefer
    with open(propeller_name_json, "r", encoding="utf-8") as f:
        data = json.load(f)

    required_J = brentq(find_J, 0.01, 1, args=(T, v, data, propeller_diameter_m, rho)) # Add def find_J

    rpm = v * 60 / (required_J * propeller_diameter_m)
    c_p = get_cp(data, rpm, required_J)
    P_required = rho * (v / required_J)**3 * propeller_diameter_m**2 * c_p

    I_esc = P_required / rpm * K_v + I0
    U_esc = rpm / K_v + I_esc * R_i
    eta_motor = P_required / (U_esc * I_esc)
    
    eta_propeller = get_eta_propeller(data, rpm, required_J)

    eta_esc = get_battery_current(U_esc, I_esc, SoC, Q_battery, C_rate, 3)

    powertrain_efficiency_placeholder = eta_propeller * eta_motor * eta_esc
    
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

def find_J(required_J, drag, v, data, propeller_diameter_m, rho): # Add eta_propeller
    rpm = v * 60 / (required_J * propeller_diameter_m)
    c_t = get_ct(data, rpm, required_J)
    T_required = rho * (v / required_J)**2 * propeller_diameter_m**2 * c_t
    return T_required - drag


def get_ct(data, rpm, J):
    rpms = sorted(int(k) for k in data["data_by_rpm"].keys()) # Creates a sorted list of all RPM values
    rpm_clipped = np.clip(rpm, rpms[0], rpms[-1]) # Updated rpm w.r.t entry BCs: if rpm < 1000 or rpm > 20000, the smallest and highest values are taken 
    
    idx = np.searchsorted(rpms, rpm_clipped) # Finds the index, where the rpm will be entered (i.e idx of 6000 for rpm = 5600)
    r_low = rpms[max(0, idx - 1)] # Capture the value of lower neighbor (5000 for rpm = 5600)
    r_high = rpms[min(len(rpms) - 1, idx)] # Capture the value of highter neighbor (6000 for rpm = 5600)
    
    rows_low = data["data_by_rpm"][str(r_low)] # Captures all the coefficients and other value from json for r_low
    ct_low = np.interp(J, [r["J"] for r in rows_low], [r["Ct"] for r in rows_low]) # Ouputs the ct_value for the given J at r_low
    
    if r_low == r_high:
        return float(ct_low)
        
    rows_high = data["data_by_rpm"][str(r_high)] # Captures all the coefficients and other value from json for r_high
    ct_high = np.interp(J, [r["J"] for r in rows_high], [r["Ct"] for r in rows_high]) # Ouputs the ct_value for the given J at r_high
    
    # Linear interpolation between r_low и r_high
    weight = (rpm_clipped - r_low) / (r_high - r_low) # (10400 - 10000) / (11000 - 10000) = 0.4 (for rpm = 10400)
    return float(ct_low + weight * (ct_high - ct_low)) # return c_t value for the exact rpm value


def get_cp(data, rpm, J):
    rpms = sorted(int(k) for k in data["data_by_rpm"].keys()) # Creates a sorted list of all RPM values
    rpm_clipped = np.clip(rpm, rpms[0], rpms[-1]) # Updated rpm w.r.t entry BCs: if rpm < 1000 or rpm > 20000, the smallest and highest values are taken 
    
    idx = np.searchsorted(rpms, rpm_clipped) # Finds the index, where the rpm will be entered (i.e idx of 6000 for rpm = 5600)
    r_low = rpms[max(0, idx - 1)] # Capture the value of lower neighbor (5000 for rpm = 5600)
    r_high = rpms[min(len(rpms) - 1, idx)] # Capture the value of highter neighbor (6000 for rpm = 5600)
    
    rows_low = data["data_by_rpm"][str(r_low)] # Captures all the coefficients and other value from json for r_low
    cp_low = np.interp(J, [r["J"] for r in rows_low], [r["Cp"] for r in rows_low]) # Ouputs the cp_value for the given J at r_low
    
    if r_low == r_high:
        return float(cp_low)
        
    rows_high = data["data_by_rpm"][str(r_high)] # Captures all the coefficients and other value from json for r_high
    cp_high = np.interp(J, [r["J"] for r in rows_high], [r["Cp"] for r in rows_high]) # Ouputs the cp_value for the given J at r_high
    
    # Linear interpolation between r_low и r_high
    weight = (rpm_clipped - r_low) / (r_high - r_low) # (10400 - 10000) / (11000 - 10000) = 0.4 (for rpm = 10400)
    return float(cp_low + weight * (cp_high - cp_low)) # return c_t value for the exact rpm value

    
def get_eta_propeller(data, rpm, J): # Pe & eta_propeller are the same things, but differnt names
    rpms = sorted(int(k) for k in data["data_by_rpm"].keys()) # Creates a sorted list of all RPM values
    rpm_clipped = np.clip(rpm, rpms[0], rpms[-1]) # Updated rpm w.r.t entry BCs: if rpm < 1000 or rpm > 20000, the smallest and highest values are taken 
    
    idx = np.searchsorted(rpms, rpm_clipped) # Finds the index, where the rpm will be entered (i.e idx of 6000 for rpm = 5600)
    r_low = rpms[max(0, idx - 1)] # Capture the value of lower neighbor (5000 for rpm = 5600)
    r_high = rpms[min(len(rpms) - 1, idx)] # Capture the value of highter neighbor (6000 for rpm = 5600)
    
    rows_low = data["data_by_rpm"][str(r_low)] # Captures all the coefficients and other value from json for r_low
    Pe_low = np.interp(J, [r["J"] for r in rows_low], [r["Pe"] for r in rows_low]) # Ouputs the Pe_value for the given J at r_low
    
    if r_low == r_high:
        return float(Pe_low)
        
    rows_high = data["data_by_rpm"][str(r_high)] # Captures all the coefficients and other value from json for r_high
    Pe_high = np.interp(J, [r["J"] for r in rows_high], [r["Pe"] for r in rows_high]) # Ouputs the Pe_value for the given J at r_high
    
    # Linear interpolation between r_low и r_high
    weight = (rpm_clipped - r_low) / (r_high - r_low) # (10400 - 10000) / (11000 - 10000) = 0.4 (for rpm = 10400)
    return float(Pe_low + weight * (Pe_high - Pe_low)) # return Pe value for the exact rpm value


def get_battery_voltage(soc, I_battery, Q, C, s=3):
    """
    Returns the battery voltage w.r.t SoC & current of the battery
    """
    # Typical OCV curve of Li-Po battery cell 
    soc_points = [0.00, 0.05, 0.15, 0.30, 0.50, 0.75, 0.90, 1.00]
    u_cell_points = [3.20, 3.45, 3.62, 3.70, 3.76, 3.88, 4.05, 4.20]
    
    # U0(SoC)
    soc_clipped = np.clip(soc, 0.0, 1.0) # Boundary restrictions
    U0 = s * float(np.interp(soc_clipped, soc_points, u_cell_points))
    
    # Internal battery resistance
    Q_Ah = Q / 3600.0
    R_internal_cell = (3.367e-3 * C + 0.4097) / (C * Q_Ah)
    R_batt = s * R_internal_cell
    
    # U_battery under external load
    U_battery = U0 - I_battery * R_batt
    return U_battery


def get_battery_current(U_esc_out, I_esc, soc, Q, C, s=3):
    """
    Returns the battery current I_battery [А] via brentq out of ESC power balance.
    """
    P_esc_out = U_esc_out * I_esc 

    U0 = get_battery_voltage(soc, I_battery=0.0, Q=Q, C=C, s=s)
    Q_Ah = Q / 3600.0
    R_batt = s * ((3.367e-3 * C + 0.4097) / (C * Q_Ah))

    I_max_limit = U0 / (2.0 * R_batt)

    def esc_power_residual(I_bat):
        U_bat = U0 - I_bat * R_batt
        theta_esc = U_esc_out / U_bat
        eta_esc = 0.75 + 0.2 * theta_esc
        P_bat = U_bat * I_bat
        return P_bat * eta_esc - P_esc_out

    if esc_power_residual(I_max_limit) < 0:
        raise ValueError("Battery cannot supply the required power at current SoC")

    I_battery = brentq(esc_power_residual, 0.0, I_max_limit)
    U_battery = U0 - I_battery * R_batt
    theta_esc = U_esc_out / U_battery
    eta_esc = 0.75 + 0.2 * theta_esc
    
    if theta_esc > 1.0:
        raise ValueError(f"Required throttle theta_ESC = {theta_esc:.2f} > 1.0 (not enough voltage)")

    return eta_esc