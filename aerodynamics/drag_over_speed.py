# python -m aerodynamics.drag_over_speed

import aerodynamics as aero
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
import numpy as np
import pandas as pd
import initializations as init

from aerodynamics import aerodynamics as aero
from aerodynamics import tail_development as td

"""def airspeed_drag_polar(design_variables, alpha_deg):
    drag = []
    speed = []
    wing_obj = aero.prepare(design_variables)
    for V in range(31):
        
        table, results = wing_obj.sweep(V)
        CD_w = table.loc[table["alpha_deg"] == alpha_deg, "CD"].tolist()[0]
        CL_w = table.loc[table["alpha_deg"] == alpha_deg, "CL"].tolist()[0]
        #print(CD_w)
        #print(np.where(CL == CL_req)[0].tolist())
        S = wing_obj.S
        drag += [((CD_w + aero.zero_lift_drag_coefficient(design_variables)) * S + 0.05 * 0.09 * 1.28) * 0.5 * init.rho * V**2]
        speed += [V]
    #print("Speed: ", speed, "Drag: ", drag)
    return (speed, drag)"""
# Need to select a CL: Find the index of tne given CL then take CD. CL dependent on alpha. Use sweep for that.
def airspeed_drag_polar_2(design_variables, m, c_fe, Swet_over_Sref, adjustment_factor = 1):
    drag = []
    speed = []
    wing_obj = aero.prepare(design_variables)
    for V in range(8, 31):
        S = wing_obj.S
        drag += [(c_fe * Swet_over_Sref * 0.5 * init.rho * V**2 + 2 * (m * init.g)**2 / (td.wing_CL_alpha(wing_obj) * init.rho * V**2 * S)) * adjustment_factor]
        speed += [V]
    #print("Speed: ", speed, "Drag: ", drag)
    return (speed, drag)


def main():
    aero.configure(aero.AeroSettings(xfoil_path=r"C:\\xfoil\\xfoil.exe", n_llt_panels=30)) #30
    #(speed, drag) = airspeed_drag_polar(BASELINE_DESIGN, 0)
    c_fe = 0.0045 # 0.0055 for Single engine piston general aviation aircraft, 0.0026 for civil transport
    adjustment_factor = 0.6 # default from literature: 1; can help to flatten the curve a bit; purely based on a guess, that the aero efficiency is a little bit higher, than with 1. NEEDS TO BE VERIFIED! 
    # Swet/Sref was chosen to be around 3, given the comparably high wingspan of 
    (speed, drag) = airspeed_drag_polar_2(BASELINE_DESIGN, 2.148, c_fe, 3, adjustment_factor)
    #(speed2, drag2) = airspeed_drag_polar_2(BASELINE_DESIGN, 2.148, c_fe, 3.4, adjustment_factor)
    import matplotlib.pyplot as plt
    
    plt.plot(speed, drag, label="Swet_over_Sref = 3")
    #plt.plot(speed2, drag2, label="Swet_over_Sref = 3.4")
    plt.legend()
    plt.xlabel("Airspeed [m/s]")
    plt.ylabel("Drag [N]")
    plt.grid()
    plt.show()


if __name__ == "__main__":
    main()

'''
CD = CD0 + CDi = CD0 + CL**2 / (pi() * S * e)


'''