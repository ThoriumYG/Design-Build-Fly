# mass_print.py
# Step 7: masses (printed parts and all other parts)
# Step 9: mass table with x_CG, printing time and cost
# x is measured from the wing spar, + = towards the tail.

import math

import initializations as init


def shell_mass(panel):
    """Printed shell of one panel: m = rho_PETG * (2*t_shell*S_wet + infill*V) [kg]."""
    return init.rho_PETG * (2 * init.t_shell * panel.wetted_area + init.infill * panel.volume)


def shell_mean_chord(panel):
    """Chord averaged with the shell mass of every piece. The centroid of a section is
    at x_centroid*c, so the shell centroid is at x_centroid * this chord."""
    weight = 2 * init.t_shell * panel.wetted_pieces + init.infill * panel.volume_pieces
    chord_middle = (panel.chord[:-1] + panel.chord[1:]) / 2
    return (weight * chord_middle).sum() / weight.sum()


def printed_volume(panel, web):
    """Printed material of one panel: shell + infill + spar web [m^3]."""
    return 2 * init.t_shell * panel.wetted_area + init.infill * panel.volume + web.volume


def print_cost(print_time):
    """Printing cost + penalty [EUR] (RFP p. 8, eq. 4 and 5), print_time = all parts [s]:
    10 EUR/h * T_print + e^(0.4/h * (T_print - 30 h))."""
    return (init.print_cost_rate * print_time
            + math.exp(init.k_print_penalty * (print_time - init.T_print_free)))


def fixed_parts(inputs):
    """All parts that are not structure: (name, mass [kg], x [m from the spar]).
    Masses from initializations.py; the chosen parts and the positions we place
    (battery, gear) from the inputs; motor and propeller positions from initializations.py."""
    parts = []
    for name, (x, mass, cost) in init.fixed_components.items():  # RFP parts (incl. ESC, boom)
        parts.append((name, mass, x))
    # propulsion
    parts.append(("motor", init.motors[inputs["motor"]][0], init.x_motor))
    parts.append(("propeller", init.propellers[inputs["propeller"]][2], init.x_prop))
    parts.append(("battery", init.batteries[inputs["battery"]][3], inputs["x_battery"]))
    # main gear: gear, adaptor and all wheels except the nose wheel
    x_main = inputs["x_main_gear"]
    parts.append(("main_gear", init.main_gears[inputs["main_gear"]][2], x_main))
    parts.append(("main_gear_adaptor", init.main_gear_adaptor[0], x_main))
    parts.append(("main_wheels", (inputs["n_wheels"] - 1) * init.wheel[0], x_main))
    # nose gear: wire (sold per length), adaptor and 1 wheel
    x_nose = inputs["x_nose_gear"]
    parts.append(("nose_gear_wire", inputs["nose_gear_length"] * init.m_per_l_nose_gear, x_nose))
    parts.append(("nose_gear_adaptor", init.nose_gear_adaptor[0], x_nose))
    parts.append(("nose_wheel", init.wheel[0], x_nose))
    return parts


class MassTable:
    """List of (name, mass [kg], x [m from the spar]) -> total mass and centre of gravity."""

    def __init__(self):
        self.items = []

    def add(self, name, mass, x):
        self.items.append((name, mass, x))

    def total_mass(self):
        return sum(mass for name, mass, x in self.items)

    def x_cg(self):
        return sum(mass * x for name, mass, x in self.items) / self.total_mass()
