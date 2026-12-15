"""
run_baseline.py

Runs ONE design (default: BASELINE_DESIGN) through all team functions and prints
  1. the mass breakdown (structures.mass_table): every part with mass and x,
     grouped into structure / fixed RFP parts / propulsion / landing gear,
     plus total mass, centre of gravity and the structure checks
  2. the cost breakdown (cost_AC, RFP eq. 6): bought parts, CFRP spar caps,
     printing and printing penalty
  3. the mission (mission_sim, phase by phase) and the score with its factors

Run from the repo root:
    python -m analysis_and_optimization.run_baseline

Another design:  run_baseline.main({**BASELINE_DESIGN, "wing_span": 1.8})
"""

import initializations as init
from aerodynamics import aerodynamics
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN
from performance import mission_sim as msim
from performance.score_calculation import aircraft_cost, calc_score
from propulsion import propulsion
from structure import structures

# Mass table names per group (every other name = fixed RFP part)
STRUCTURE_PARTS = ("wing_shell", "wing_spar_rods", "wing_spar_web",
                   "tail_shell", "tail_spar_rods", "tail_spar_web")
PROPULSION_PARTS = ("motor", "propeller", "battery", "esc")
GEAR_PARTS = ("main_gear", "main_gear_adaptor", "main_wheels",
              "nose_gear_wire", "nose_gear_adaptor", "nose_wheel")


def _group(name):
    if name in STRUCTURE_PARTS:
        return "Structure (printed + CFRP)"
    if name in PROPULSION_PARTS:
        return "Propulsion"
    if name in GEAR_PARTS:
        return "Landing gear"
    return "Fixed RFP parts"


def print_mass_breakdown(dv):
    """Mass breakdown from structures.mass_table, grouped, with total mass and CG.
    Returns the total mass [kg]."""
    table = structures.mass_table(dv)  # (name, mass [kg], x from spar [m], x from root LE [m])
    result = structures.structure_result(dv)
    total = sum(row[1] for row in table)

    groups = {}
    for row in table:
        groups.setdefault(_group(row[0]), []).append(row)

    print("\n=== MASS BREAKDOWN ===")
    print(f"{'part':<22}{'mass [g]':>10}{'share':>8}{'x from root LE [mm]':>22}")
    for group in ("Structure (printed + CFRP)", "Fixed RFP parts", "Propulsion", "Landing gear"):
        rows = groups.get(group, [])
        subtotal = sum(r[1] for r in rows)
        print(f"-- {group}: {subtotal * 1e3:.0f} g ({subtotal / total:.0%})")
        for name, mass, _x_spar, x_le in sorted(rows, key=lambda r: -r[1]):
            print(f"   {name:<19}{mass * 1e3:>10.1f}{mass / total:>8.1%}{x_le * 1e3:>22.0f}")
    print(f"{'TOTAL':<22}{total * 1e3:>10.1f}")
    print(f"centre of gravity: {structures.CG_position(dv) * 1e3:.0f} mm behind the wing root LE")
    print(f"aircraft_mass() = {structures.aircraft_mass(dv):.3f} kg "
          f"(mass loop {'converged' if result.converged else 'NOT converged'})")

    failed = result.failed_checks()
    print("structure checks: " + ("all passed" if not failed else "FAILED"))
    for item in failed:
        print(f"   - {item}")
    for item in result.warnings:
        print(f"   warning: {item}")
    return total


def print_cost_breakdown(dv):
    """Cost breakdown of cost_AC (RFP eq. 6). Returns cost_AC [EUR]."""
    T_print = structures.printing_time(dv)  # [s]
    cost_printing = init.print_cost_rate * T_print
    cost_penalty = structures.printing_cost(dv) - cost_printing
    fixed = sum(part[2] for part in init.fixed_components.values())

    items = [
        ("Fixed RFP parts (table 1)", fixed, f"{len(init.fixed_components)} parts"),
        ("Motor", init.motors[dv["motor"]][1], dv["motor"]),
        ("Propeller", init.propellers[dv["propeller"]][3], dv["propeller"]),
        ("Battery", propulsion.battery(dv)[4], dv["battery"]),
        ("Landing gear", propulsion.landing_gear_cost(dv),
         f"{dv.get('main_gear', '190x95')}, {dv.get('n_wheels', 3)} wheels, "
         f"{dv.get('nose_gear_length', 0.15) * 1e3:.0f} mm nose wire"),
        ("CFRP spar caps", structures.spar_cap_cost(dv),
         f"{structures.spar_cap_length(dv):.2f} m of rod"),
        ("Printing", cost_printing,
         f"{T_print / 3600:.1f} h, {structures.structure_result(dv).printed_volume * 1e6:.0f} cm^3"),
        ("Printing penalty", cost_penalty, f"e^(0.4 (T - 30 h))"),
    ]
    cost_ac = aircraft_cost(dv)
    total = sum(item[1] for item in items)

    print("\n=== COST BREAKDOWN (cost_AC, RFP eq. 6) ===")
    print(f"{'item':<28}{'cost [EUR]':>11}{'share':>8}   details")
    for name, cost, details in items:
        print(f"{name:<28}{cost:>11.2f}{cost / cost_ac:>8.1%}   {details}")
    print(f"{'TOTAL cost_AC':<28}{cost_ac:>11.2f}")
    if abs(total - cost_ac) > 0.01:
        print(f"WARNING: items add up to {total:.2f} EUR, aircraft_cost() = {cost_ac:.2f} EUR")
    return cost_ac


def main(design_variables=None):
    dv = BASELINE_DESIGN if design_variables is None else design_variables
    aerodynamics.configure(AERO_SETTINGS)  # set up XFOIL and the aero settings once

    m = print_mass_breakdown(dv)
    cost = print_cost_breakdown(dv)

    print("\n=== AERODYNAMICS ===")
    S = aerodynamics.wing_area(dv)
    CL_max = aerodynamics.CL_max(dv)
    v_stall = aerodynamics.stall_speed(m, S, CL_max)
    mac = aerodynamics.get_model(dv).mac  # mean aerodynamic chord of the lifting-line geometry
    print(f"S = {S:.3f} m^2, AR = {dv['wing_span'] ** 2 / S:.1f}, MAC = {mac * 1e3:.1f} mm, "
          f"CL_max = {CL_max:.2f}, v_stall = {v_stall:.2f} m/s")

    print("\n=== MISSION ===")
    t_mission, d_to = msim.mission_sim(dv, verbose=True)

    print("\n=== SCORE ===")
    score = calc_score(t_mission, cost, v_stall, d_to, verbose=True)
    print(f"\nSUMMARY: m = {m:.3f} kg | cost_AC = {cost:.2f} EUR | T_mission = {t_mission:.1f} s"
          f" | d_to = {d_to:.1f} m | v_stall = {v_stall:.2f} m/s | score = {score:.2f}")
    return score


if __name__ == "__main__":
    main()
