# mass_print.py
# Step 2 and 7: masses
# Step 9: mass table with x_CG, and print time / cost
# x is measured from the wing spar (joiner), negative = forward.

import math
from dataclasses import dataclass

import initializations as init


class Mass_Model:

    def __init__(self, m_fixed):
        self.m_fixed = m_fixed

    def shell_mass(self, panels):
        # course formula (RFP S12/S13): m_shell = rho_PETG*(2*t_shell*S_wet + infill*V)
        m = 0.0
        for panel in panels:
            m = m + init.rho_PETG * (2 * init.t_shell * panel.S_wet + init.infill * panel.V)
        return m

    def spar_mass(self, rod_length, web_volume):
        # step 7: m_spar = rod length*m_per_l_CFRP + web volume*rho_PETG
        return rod_length * init.m_per_l_CFRP + web_volume * init.rho_PETG

    def total_mass(self, m_shells, m_spar):
        # m = m_fixed + shells + spar (steps 2 and 7)
        return self.m_fixed + m_shells + m_spar


@dataclass
class Mass_Item:
    name: str
    mass: float  # [kg]
    x_CG: float  # [m], NaN if we do not know it


class Mass_Budget:

    def __init__(self):
        self.items = []

    def add(self, name, mass, x_CG):
        self.items.append(Mass_Item(name, mass, x_CG))

    def total_mass(self):
        m = 0.0
        for item in self.items:
            m = m + item.mass
        return m

    def x_CG(self):
        # x_CG of all items where we know x (items with NaN are skipped)
        m = 0.0
        moment = 0.0
        for item in self.items:
            if not math.isnan(item.x_CG):
                m = m + item.mass
                moment = moment + item.mass * item.x_CG
        return moment / m


def fixed_parts(inputs):
    # all parts that are not structure, as a list of (name, mass [kg], x [m from the spar]):
    # fixed RFP parts, motor, propeller, battery and landing gear.
    # The chosen components (motor_key, battery_key, ...) and the x positions come from
    # the inputs (structure_inputs.py), the masses from initializations.py.
    parts = []

    # fixed RFP parts (tail_boom, wing_joiner and esc are already in here)
    for name in init.fixed_components:
        x, mass, cost = init.fixed_components[name]
        parts.append((name, mass, x))

    # propulsion
    parts.append(("motor", init.motors[inputs["motor_key"]][0], init.x_motor))
    parts.append(("propeller", init.propellers[inputs["propeller_key"]][2], init.x_prop))
    parts.append(("battery", init.batteries[inputs["battery_key"]][3], inputs["x_battery"]))

    # main gear: gear + adaptor + all wheels except the nose wheel
    main_gear_mass = (init.main_gears[inputs["main_gear_key"]][2] + init.main_gear_adaptor[0]
                      + (inputs["n_wheels"] - 1) * init.wheel[0])
    parts.append(("main_gear", main_gear_mass, inputs["x_main_gear"]))

    # nose gear: wire (sold per length) + adaptor + 1 wheel
    nose_gear_mass = (inputs["l_nose_gear"] * init.m_per_l_nose_gear + init.nose_gear_adaptor[0]
                      + init.wheel[0])
    parts.append(("nose_gear", nose_gear_mass, inputs["x_nose_gear"]))

    return parts


def shell_mean_chord(panel):
    # average chord of the shell, weighted with how heavy every piece of the shell is.
    # The centroid of a section is at x_c*c, so the shell centroid is at x_c * this chord.
    # (rho_PETG is the same everywhere, so we can leave it out)
    weight_sum = 0.0
    weight_times_c = 0.0
    for i in range(panel.n_stations - 1):
        weight = 2 * init.t_shell * panel.S_seg[i] + init.infill * panel.V_seg[i]
        c_middle = (panel.c[i] + panel.c[i + 1]) / 2
        weight_sum = weight_sum + weight
        weight_times_c = weight_times_c + weight * c_middle
    return weight_times_c / weight_sum


@dataclass
class Print_Job:
    name: str
    volume: float  # [m^3]
    T_print: float  # [s]
    cost: float  # printing cost of this job, without the penalty [EUR]


class Print_Planner:

    def printed_volume(self, panel, web_volume):
        # printed volume = shell + infill + web
        shell = 2 * init.t_shell * panel.S_wet
        infill = init.infill * panel.V
        return shell + infill + web_volume

    def job(self, name, volume):
        # T_print = V/print_rate, cost = print_cost_rate*T_print
        # (the penalty depends on the TOTAL print time, see printing_penalty)
        T_print = volume / init.print_rate
        cost = init.print_cost_rate * T_print
        return Print_Job(name, volume, T_print, cost)


def printing_penalty(T_print_total):
    # RFP p. 8, eq. 5: cost_penalty = e^(0.4/h * (T_print - 30 h)) [EUR], T_print = all parts
    return math.exp(init.k_print_penalty * (T_print_total - init.T_print_free))
