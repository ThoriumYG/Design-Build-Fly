# check_steps.py
"""
Checks every step of the structures code on its own against a hand calculation.

    python Structure/check_steps.py          all steps
    python Structure/check_steps.py 4        only step 4
    python Structure/check_steps.py 0 5 out  steps 0, 5 and the outputs

Every line compares what the code gives with a value calculated here in a
different, simple way (closed formula or a fine numeric integral), and prints
PASS or FAIL. Simple test cases (constant chord, constant load) are used where
the exact answer is known.
"""

import math
import os
import sys
import tempfile

import numpy as np

project_folder = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if project_folder not in sys.path:
    sys.path.insert(0, project_folder)

import initializations as init
import importlib

# the name of this folder ("Structure"), so the imports work whatever it is called
package = os.path.basename(os.path.dirname(os.path.abspath(__file__)))


def load(name):
    return importlib.import_module(package + "." + name)


Airfoil = load("airfoil").Airfoil
Panel, V_Tail = load("geometry").Panel, load("geometry").V_Tail
Tabulated_Lift, Beam_Integrator = load("loads").Tabulated_Lift, load("loads").Beam_Integrator
Spar_Cap_Sizer, Spar_Web_Sizer = load("sizing").Spar_Cap_Sizer, load("sizing").Spar_Web_Sizer
Torsion_Check, Boom_Torsion_Check = load("checks").Torsion_Check, load("checks").Boom_Torsion_Check
fixed_parts = load("mass_print").fixed_parts
run_structure = load("analysis").run_structure
si = load("structure_inputs")
structures = load("structures")

failures = []


def compare(name, code_value, hand_value, rel_tol=1e-6):
    error = abs(code_value - hand_value) / max(abs(hand_value), 1e-12)
    ok = error <= rel_tol
    if not ok:
        failures.append(name)
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {name:<42} code {code_value:<14.6g} hand {hand_value:<14.6g} err {error:.1e}")


def naca_half_thickness(x, t):
    return t / 0.2 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)


def test_panel(c_root=0.20, c_tip=0.14, s_p=0.75, airfoil="NACA0012", n=101):
    return Panel("test", c_root, c_tip, s_p, Airfoil(airfoil), n)


# ----------------------------------------------------------------------------
def step_0():
    print("Step 0: airfoil shape numbers (NACA0012, fine numeric integral)")
    foil = Airfoil("NACA0012", n_points=401)
    x = np.linspace(0, 1, 200001)
    y_t = naca_half_thickness(x, 0.12)
    a = np.trapezoid(2 * y_t, x)
    compare("area a", foil.a, a, 1e-3)
    compare("centroid x_c", foil.x_c, np.trapezoid(2 * y_t * x, x) / a, 1e-3)
    compare("thickness t_25", foil.t_25, 2 * naca_half_thickness(0.25, 0.12), 1e-4)
    # outline length: both sides, from the fine curve
    p = 2 * np.sum(np.sqrt(np.diff(x)**2 + np.diff(y_t)**2))
    compare("perimeter p", foil.p, p, 2e-3)

    print("Step 0: a .dat file gives the same numbers as the NACA equations")
    naca = Airfoil("NACA2412")
    path = os.path.join(tempfile.mkdtemp(), "test.dat")
    with open(path, "w") as file:
        file.write("NACA 2412\n")
        for xi, yi in zip(naca.x, naca.y):
            file.write(f"{xi:.8f} {yi:.8f}\n")
    dat = Airfoil(path)
    compare("dat file area a", dat.a, naca.a, 1e-6)
    compare("dat file t_25", dat.t_25, naca.t_25, 1e-6)


def step_1_2():
    print("Steps 1-2: panel geometry, volume and wetted area (closed formulas)")
    cr, ct, s = 0.20, 0.14, 0.75
    panel = test_panel(cr, ct, s)
    foil = panel.airfoil
    compare("chord at the middle", panel.c[50], (cr + ct) / 2)
    compare("h at the root", panel.h[0], foil.t_25 * cr - 4 * init.t_shell - init.d_CFRP_rod)
    # A(y) = a*c(y)^2 with c linear -> V = a*s*(cr^2 + cr*ct + ct^2)/3 (exact)
    compare("volume V", panel.V, foil.a * s * (cr**2 + cr * ct + ct**2) / 3)
    compare("wetted area S_wet", panel.S_wet, foil.p * s * (cr + ct) / 2)
    compare("planform area S_ref", panel.S_ref, s * (cr + ct) / 2)

    print("Steps 1-2: chord shape from a function (Aero's superellipse, ellipticity 1.5)")
    n, lam = 1.5, 0.3

    def chord(eta):  # same formula as aerodynamics/wing_creation.py Wing.chord
        return cr * (1.0 - eta**n * (1.0 - lam**n)) ** (1.0 / n)

    panel = Panel("test", cr, cr * lam, s, foil, 2001, chord_function=chord)
    eta = np.linspace(0, 1, 400001)
    compare("chord at the tip = taper*c_root", panel.c[-1], lam * cr)
    compare("planform area = integral of c", panel.S_ref, np.trapezoid(chord(eta), eta) * s, 1e-5)
    compare("volume = integral of a*c^2", panel.V, np.trapezoid(foil.a * chord(eta)**2, eta) * s, 1e-5)


def step_3_4():
    print("Step 3: lift scaled so that the integral of L' is F/2")
    panel = test_panel()
    F = 200.0
    lift = Tabulated_Lift(si.dummy_lift_y, si.dummy_lift_L, F)
    L_prime = lift.distribution(panel)
    compare("integral of L'", np.trapezoid(L_prime, panel.eta), F / 2)

    print("Step 4: constant L' = w  ->  Q_root = w*s, M_root = w*s^2/2")
    w = 50.0
    loads = Beam_Integrator(w * panel.s_p).integrate(panel, np.full(panel.n_stations, w))
    compare("Q at the root", loads.Q[0], w * panel.s_p)
    compare("M_b at the root", loads.M_b[0], w * panel.s_p**2 / 2)
    compare("Q at the tip (= 0)", loads.Q[-1] + 1, 1.0)
    compare("eta_cp (= s/2)", loads.eta_cp, panel.s_p / 2)

    print("Step 4: elliptic L'  ->  M_root = F/2 * 4*s/(3*pi)")
    loads = Beam_Integrator(F / 2).integrate(panel, L_prime)
    compare("Q at the root", loads.Q[0], F / 2, 1e-3)
    compare("M_b at the root", loads.M_b[0], F / 2 * 4 * panel.s_p / (3 * math.pi), 5e-3)


def step_5_6():
    print("Steps 5-6: spar caps and web at the root")
    panel = test_panel()
    F = 200.0
    L_prime = Tabulated_Lift(si.dummy_lift_y, si.dummy_lift_L, F).distribution(panel)
    loads = Beam_Integrator(F / 2).integrate(panel, L_prime)
    caps = Spar_Cap_Sizer(si.sigma_c, si.l_rod_extension).size(panel, loads)
    web = Spar_Web_Sizer(si.tau_allow).size(panel, loads)

    M_rod = math.pi / 4 * init.d_CFRP_rod**2 * si.sigma_c * panel.h[0]
    compare("N_req at the root", caps.N_req[0], loads.M_b[0] / M_rod)
    compare("N at the root", caps.N[0], math.ceil(loads.M_b[0] / M_rod))
    compare("MS caps at the root", caps.MS[0], caps.N[0] * M_rod / loads.M_b[0] - 1)
    ok = all(caps.N[i] >= caps.N[i + 1] for i in range(len(caps.N) - 1))
    compare("N never grows toward the tip (1 = yes)", float(ok), 1.0)
    compare("rod 1 length = s_p", caps.rod_lengths[0], panel.s_p)
    if len(caps.rod_lengths) > 1:
        # rod 2 ends where N_req = 1, plus the extension
        end = caps.rod_lengths[1] - si.l_rod_extension
        compare("N_req where rod 2 ends (= 1)", float(np.interp(end, panel.eta, caps.N_req)), 1.0, 1e-3)
    t_web = 2 * init.t_shell
    compare("tau web at the root", web.tau[0], 1.5 * loads.Q[0] / (t_web * panel.h[0]))
    compare("web volume", web.volume, np.trapezoid(t_web * panel.h, panel.eta))


def step_7():
    print("Step 7: mass loop (values from the full run)")
    r = run_structure()
    shells = 0.0
    for panel in r.wing.panels + r.v_tail.panels:
        shells = shells + init.rho_PETG * (2 * init.t_shell * panel.S_wet + init.infill * panel.V)
    compare("shells = rho*(2*t*S_wet + infill*V)", r.m_wing_shell + r.m_tail_shell, shells)
    m_parts = sum(mass for name, mass, x in fixed_parts(r.inputs))
    compare("m_fixed = sum of the parts", r.m_fixed, m_parts)
    compare("m = m_fixed + shells + spar", r.m, r.m_fixed + shells + r.m_spar)
    spar = (r.rod_length_wing + r.rod_length_tail) * init.m_per_l_CFRP \
        + (2 * r.wing_web.volume + r.tail_webs[0].volume + r.tail_webs[1].volume) * init.rho_PETG
    compare("m_spar = rods + webs", r.m_spar, spar)
    change = abs(r.m_history[-1] - r.m_history[-2]) / r.m_history[-1]
    compare("loop converged (1 = yes)", float(r.converged and change <= si.mass_tolerance), 1.0)
    # the wing loads belong to the mass of the last loop pass
    compare("Q_root = n_z*SF*m*g/2", r.wing_loads.Q[0], init.n_z * init.SF * r.m_history[-2] * init.g / 2, 1e-3)


def step_8():
    print("Step 8a: torsion, constant chord -> twist_tip = m_t*s^2/(2*G*I_T)")
    panel = test_panel(0.20, 0.20, 0.75)
    torsion = Torsion_Check(si.CM, si.G, init.v_torsion).check(panel)
    q = 0.5 * init.rho * init.v_torsion**2
    m_t = abs(si.CM) * q * 0.20**2
    t = 2 * init.t_shell
    A_m = panel.A[0] - panel.P[0] * t / 2
    I_T = 4 * A_m**2 * t / panel.P[0]
    compare("twist at the tip", torsion.twist_tip, m_t * 0.75**2 / (2 * si.G * I_T), 1e-6)

    print("Step 8b: V-tail load split and boom torsion")
    tail = V_Tail(si.s_p, si.c_root_tail, si.c_tip_tail, Airfoil(si.tail_airfoil), si.gamma, 11)
    N_1, N_2 = tail.split_load(si.L_t, si.Y)
    compare("(N_1 + N_2)*cos(gamma) = L_t", (N_1 + N_2) * math.cos(si.gamma), si.L_t)
    compare("(N_1 - N_2)*sin(gamma) = Y", (N_1 - N_2) * math.sin(si.gamma), si.Y)
    eta_cp = 0.1
    boom = Boom_Torsion_Check(init.d_boom, si.d_boom_inner, si.G_boom, init.l_boom).check(N_1, N_2, eta_cp)
    J = math.pi * (init.d_boom**4 - si.d_boom_inner**4) / 32
    T = abs(N_1 - N_2) * eta_cp
    compare("boom tau", boom.tau, T * init.d_boom / 2 / J)
    compare("boom twist", boom.twist, T * init.l_boom / (si.G_boom * J))

    print("Step 8d: tail area ratio")
    r = run_structure()
    S_tail = 2 * si.s_p * (si.c_root_tail + si.c_tip_tail) / 2 * math.cos(si.gamma)
    compare("tail area / wing area", r.tail_area_ratio, S_tail / (si.b * (si.c_root + si.c_tip) / 2))


def step_9():
    print("Step 9: print time and rod cost")
    r = run_structure()
    volume = 0.0
    for panel in r.wing.panels:
        volume = volume + 2 * init.t_shell * panel.S_wet + init.infill * panel.V + r.wing_web.volume
    for i in range(2):
        panel = r.v_tail.panels[i]
        volume = volume + 2 * init.t_shell * panel.S_wet + init.infill * panel.V + r.tail_webs[i].volume
    T_total = sum(job.T_print for job in r.print_jobs)
    compare("print time = volume / 20 cm^3/h", T_total, volume / init.print_rate)
    compare("rod cost = length * 2 EUR/m", r.rod_cost,
            (r.rod_length_wing + r.rod_length_tail) * init.cost_per_l_CFRP)


def outputs():
    print("Outputs in structures.py (what the other teams get)")
    cases = [("None", None)]
    try:
        from analysis_and_optimization.baseline_design import BASELINE_DESIGN
        from aerodynamics.wing_creation import Wing as Aero_Wing
        cases.append(("baseline", BASELINE_DESIGN))
    except ImportError as error:
        print(f"  [SKIP] BASELINE_DESIGN checks: aerodynamics cannot be imported ({error})")

    for label, dv in cases:
        r = structures.structure_result(dv)
        compare(label + ": aircraft_mass = result.m", structures.aircraft_mass(dv), r.m)
        compare(label + ": mass table total = result.m", r.mass_budget.total_mass(), r.m)
        moment = sum(item.mass * item.x_CG for item in r.mass_budget.items)
        compare(label + ": CG by hand from the mass table", structures.CG_position(dv),
                moment / r.m + 0.25 * r.inputs["c_root"])
        T = sum(job.T_print for job in r.print_jobs)
        compare(label + ": printing_time = sum of jobs", structures.printing_time(dv), T)
        compare(label + ": printing_cost = 10 EUR/h*T + e^(0.4(T-30h))", structures.printing_cost(dv),
                T / 3600 * 10 + math.exp(0.4 * (T / 3600 - 30)))
        length = r.rod_length_wing + r.rod_length_tail
        compare(label + ": spar_cap_cost = 2 EUR/m * length", structures.spar_cap_cost(dv), 2 * length)

    if len(cases) > 1:
        dv = BASELINE_DESIGN
        r = structures.structure_result(dv)
        aero = Aero_Wing(root_chord=dv["wing_root_chord"], wing_span=dv["wing_span"],
                         taper_ratio=dv["wing_taper_ratio"], ellipticity=dv["wing_ellipticity"],
                         n_panels=20)
        half = r.wing.panels[0]
        compare("baseline: b = wing_span", r.wing.b, dv["wing_span"])
        compare("baseline: root chord = Aero's", half.c[0], aero.chord(0.0))
        compare("baseline: chord at 70 % span = Aero's", float(np.interp(0.7 * half.s_p, half.eta, half.c)),
                aero.chord(0.7), 1e-3)
        compare("baseline: chord at the tip = Aero's", half.c[-1], aero.chord(1.0))
        compare("baseline: battery mass from dv", [i.mass for i in r.mass_budget.items if i.name == "battery"][0],
                init.batteries[dv["battery"]][3])


steps = {"0": step_0, "1": step_1_2, "2": step_1_2, "3": step_3_4, "4": step_3_4,
         "5": step_5_6, "6": step_5_6, "7": step_7, "8": step_8, "9": step_9, "out": outputs}

if __name__ == "__main__":
    chosen = sys.argv[1:] or ["0", "1", "3", "5", "7", "8", "9", "out"]
    done = []
    for key in chosen:
        if steps[key] not in done:
            steps[key]()
            done.append(steps[key])
    print()
    if failures:
        print(f"{len(failures)} FAILED: " + ", ".join(failures))
        sys.exit(1)
    print("all checks passed")
