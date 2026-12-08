# python -m aerodynamics.tail_development

import aerodynamics as aero
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
import numpy as np
import pandas as pd
import initializations

from aerodynamics import aerodynamics as aero

def wing_CL_alpha(wing_obj):
    # find CLalpha
    AR = wing_obj.AR
    M = initializations.v_recon / initializations.a0
    beta = np.sqrt(1 - M**2)  # For subsonic conditions
    t_c = int(wing_obj.wing_args["NACA"][-2:]) / 100
    if 0.03 <= t_c <= 0.08:
        Ksq = 1 + 1.5 * t_c
    elif 0.08 < t_c <= 0.12:
        Ksq = (1 + 0.75 * t_c) ** 2
    else:
        raise ValueError(f"Input error: t/c value {t_c} is outside the supported range (3 to 12).")
    ## Polhamus defined without wing sweep angle
    CL_alpha = (2 * np.pi * AR) / (2 + np.sqrt((AR**2 * beta**2) / Ksq + 4))
    return CL_alpha

def avg_downwash_gradient(AR, taper, z_H, l_H, b): 
    k_AR = 1/AR - 1/(1+AR**1.7)
    k_lambda = (10 - 3 * taper) / 7
    k_H = (1-abs(z_H/b)) / ((2*l_H/b)**(1/3)) # Assuming Cl_alpha at machnumber / Cl_alpha at machnumber = 0 to be 1
    return 4.44*(k_AR * k_lambda * k_H * 1)**1.19 * 1 # neglecting sweep angle
def tail_volume_coefficient(l, Sh, c_mac, Sref):
    return l * Sh / (c_mac * Sref)

def x_np(CL_alpha_w, CL_alpha_h, V_h, avg_downwash_gradient):
    return CL_alpha_h/CL_alpha_w * V_h * (1- avg_downwash_gradient)

def check_sm(x_np, x_cg, c_mac):
    return x_cg/c_mac - x_np/c_mac

def l_h_pos(tail_pos, wing_chord, tail_chord): # distance between the aerodynamic centers of wing and tail, tailpos being the distance leading edge to leading edge
    return tail_pos - 0.25 * wing_chord + 0.25 * tail_chord

def l_acW_cg(x_cg, wing_spar_position, wing_chord): #returns the distance between CG and AC
    return x_cg + wing_spar_position/100 - 0.25 * wing_chord

def wing_moment_coefficient(wing_obj, alpha, incidence, v):
    alpha_eff = alpha + incidence
    table, results = wing_obj.sweep(v)
    i = table.loc[table["alpha_deg"] == alpha_eff, "Cm"]
    j = i.tolist()[0]
    return j
    
def wing_lift_coefficient(wing_obj, alpha, incidence, v):
    alpha_eff = alpha + incidence
    table, results = wing_obj.sweep(v)
    i = table.loc[table["alpha_deg"] == alpha_eff, "CL"]
    j = i.tolist()[0]
    #print(j)
    return j
    

def moment_balance(wing_obj, tail_obj, design_velocity, x_cg, tail_pos, alpha, incidence, alpha_t, incidence_t):
    wing_moment_coefficient(wing_obj, 3, 0, design_velocity)
    # Question: is this moment actually the one around the aerodynamic center? Because then it should be const for arbitrary AoA
    M_wing = 0.5 * initializations.rho * design_velocity**2 * wing_moment_coefficient(wing_obj, alpha, incidence, design_velocity) * wing_obj.mac * wing_obj.S
    L_wing = 0.5 * initializations.rho * design_velocity**2 * wing_lift_coefficient(wing_obj, alpha, incidence, design_velocity) * wing_obj.S
    L_tail = 0.5 * initializations.rho * design_velocity**2 * wing_lift_coefficient(tail_obj, alpha_t, incidence_t, design_velocity) * tail_obj.S
    # Now return the sum of the moments from main wing airfoil, main wing lift and h. tail lift contributions
    return M_wing + L_wing * l_acW_cg(x_cg, wing_obj.wing.spar_position, wing_obj.wing.root_chord) - L_tail * l_h_pos(tail_pos, wing_obj.wing.root_chord, tail_obj.wing.root_chord)





def main():
    TAIL_DESIGN = {
        # --- flight ---
        "cruise_speed": np.arange(11, 26),  # climb + 4 cruise laps [m/s]; RFP: whole number
        # (14.0 ok, 14.5 not allowed), >= v_stall + 3 m/s
        "max_velocity": 25.0,  # highest level-flight speed [m/s]; RFP: >= 25
        # --- wing (Aerodynamics) = the arguments of wing_creation.Wing ---
        # wing area, aspect ratio and MAC are results: aerodynamics.wing_area(dv), ...
        "wing_root_chord": 0.1,  # chord at the wing root [m] # 0.1
        "wing_span": 0.3,  # tip to tip [m]; RFP: <= 2.0 # 0.3
        "wing_taper_ratio": 0.1,  # tip chord / root chord [-]
        "wing_ellipticity": 1.5,  # planform exponent [-]; 1 = straight taper, 2 = ellipse
        "wing_tip_twist": 0,  # tip twist, negative = washout [deg]; RFP: <= -1 deg
        "wing_spar_position": 50.0,  # spar position [% chord]
        "wing_NACA": "0008",  # NACA 4-digit airfoil (text)
    }
    HTP_x_position = 0.75 #m
    aero.configure(aero.AeroSettings(xfoil_path=r"C:\\xfoil\\xfoil.exe", n_llt_panels=30)) #30
    main_wing = aero.prepare(BASELINE_DESIGN)
    horizontal_tail =  aero.prepare(TAIL_DESIGN)
    l_h = l_h_pos(HTP_x_position, main_wing.wing_args["root_chord"], horizontal_tail.wing_args["root_chord"])#np.linspace(0.6, 0.75, 3)# 0.75 # horizontal tail distance
    x_cg = -0.05 #np.linspace(-0.15, 0.15, 3)
    # Calculate the current static margin:
    adg = avg_downwash_gradient(main_wing.AR, main_wing.wing_args["taper_ratio"], 0, l_h, main_wing.span)
    V_h = tail_volume_coefficient(l_h, horizontal_tail.S, main_wing.mac, main_wing.S)
    x_n = x_np(wing_CL_alpha(main_wing), wing_CL_alpha(horizontal_tail), V_h, adg)
    print(check_sm(x_n, x_cg, main_wing.mac))
    # Check the moments
    design_velocity = 20
    res = moment_balance(main_wing, horizontal_tail, design_velocity, x_cg, l_h, 3, 0, 3, -7) # Note: Caution with the step size; Trimmed between -4 and -4.5 deg incidence
    print(res)
    
    


    # Todo: Iterative solution, if the stability margin is not met
if __name__ == "__main__":
    main()
