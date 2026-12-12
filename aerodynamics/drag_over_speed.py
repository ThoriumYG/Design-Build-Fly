# python -m aerodynamics.drag_over_speed

import aerodynamics as aero
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
import numpy as np
import pandas as pd
import initializations as init

from aerodynamics import aerodynamics as aero


def airspeed_drag_polar(design_variables, alpha_deg):
    drag = []
    speed = []
    wing_obj = aero.prepare(design_variables)
    for V in range(31):
        
        table, results = wing_obj.sweep(V)
        CD_w = table.loc[table["alpha_deg"] == alpha_deg, "CD"].tolist()[0]
        #print(CD_w)
        #print(np.where(CL == CL_req)[0].tolist())
        S = wing_obj.S
        drag += [((CD_w + aero.zero_lift_drag_coefficient(design_variables)) * S + 0.05 * 0.09 * 1.28) * 0.5 * init.rho * V**2]
        speed += [V]
    #print("Speed: ", speed, "Drag: ", drag)
    return (speed, drag)
# Need to select a CL: Find the index of tne given CL then take CD. CL dependent on alpha. Use sweep for that.


def main():
    aero.configure(aero.AeroSettings(xfoil_path=r"C:\\xfoil\\xfoil.exe", n_llt_panels=30)) #30
    (speed, drag) = airspeed_drag_polar(BASELINE_DESIGN, 5)
    import matplotlib.pyplot as plt
    
    plt.plot(speed, drag)
    plt.xlabel("Airspeed [m/s]")
    plt.ylabel("Drag [N]")
    plt.grid()
    plt.show()


if __name__ == "__main__":
    main()
