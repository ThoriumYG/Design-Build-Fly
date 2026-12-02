"""
Mission bridge: runs the repo's mission + score functions for one request.

Uses performance/mission_phases.py (takeoff, climb, cruise, recon) and
performance/score_calculation.calc_score exactly as the repo defines them, in a
fresh Python process (python -B, no __pycache__ in the repo). The loop over
cruise speeds mirrors performance/mission_sim.mission_sim, but keeps the phase
results of every speed so the page can show them.
"""

import json
import subprocess
import sys

from repo_bridge import LOAD_REPO

MISSION_CODE = LOAD_REPO + r"""
req = json.loads(sys.argv[2])
with contextlib.redirect_stdout(io.StringIO()):
    from performance import mission_phases as phases
    from performance import score_calculation as sc

out = {"errors": [], "inputs": {}, "phases": [], "score": {}, "sweep": []}
dv = dict(BASELINE_DESIGN)
dv.update(req.get("dv", {}))
speeds = [float(v) for v in np.atleast_1d(BASELINE_DESIGN["cruise_speed"])]
v_sel = float(req.get("cruise_speed", speeds[0]))
out["dv"] = {k: jsonable(v) for k, v in dv.items()}

def safe(name, fn):
    try:
        return fn()
    except Exception as e:
        out["errors"].append(f"{name}: {type(e).__name__}: {e}")
        return None

m = safe("structures.aircraft_mass", lambda: structures.aircraft_mass(dv))
S = safe("aerodynamics.wing_area", lambda: aerodynamics.wing_area(dv))
CL_max = safe("aerodynamics.CL_max", lambda: aerodynamics.CL_max(dv))
polar = safe("aerodynamics.CLCD_polar", lambda: aerodynamics.CLCD_polar(dv))
T_max = safe("propulsion.max_thrust", lambda: propulsion.max_thrust(dv))
batt = safe("propulsion.battery", lambda: propulsion.battery(dv))
cost = safe("propulsion.total_component_cost", lambda: propulsion.total_component_cost(dv))
out["inputs"] = {"m": m, "S": S, "CL_max": CL_max, "T_max": T_max, "cost": cost,
                 "v_recon": init.v_recon, "rho": init.rho, "speeds": speeds,
                 "battery_Q": batt[1] if batt else None, "battery_use": init.battery_use}
out["track"] = {"cruise_straight": init.l_cruise_straight, "cruise_radius": init.r_cruise_turn,
                "recon_straight": init.l_recon_straight, "recon_radius": init.r_recon_turn,
                "n_laps": init.n_laps, "h_cruise": init.h_cruise, "vz_climb": init.vz_climb}

def power(T, v):
    return propulsion.battery_power_over_thrust(dv, T, v)

def thrust_available(v):  # same placeholder as mission_sim: static thrust at every speed
    return T_max

def fly(v_c, to):
    t_to, d_to, q_to = to
    t_cl, q_cl = phases.climb(m, S, v_c, polar, batt, power, CL_max=CL_max, T_avail=thrust_available)
    t_cr, q_cr = phases.cruise(m, S, v_c, polar, batt, power, CL_max=CL_max, T_avail=thrust_available)
    left = init.battery_use * batt[1] - (q_to + q_cl + q_cr)
    t_re, q_re = phases.recon(m, S, left, polar, batt, power, CL_max=CL_max, T_avail=thrust_available)
    return [("climb", t_cl, q_cl, v_c), ("cruise", t_cr, q_cr, v_c), ("recon", t_re, q_re, init.v_recon)]

if None not in (m, S, CL_max, polar, T_max, batt):
    v_stall = aerodynamics.stall_speed(m, S, CL_max)
    to = safe("mission_phases.takeoff", lambda: phases.takeoff(m, S, CL_max, T_max, polar, batt, power))
    if to:
        out["d_to"] = to[1]
        for v_c in speeds:  # cruise-speed sweep like mission_sim
            try:
                ph = fly(v_c, to)
                out["sweep"].append({"v": v_c, "T_mission": ph[2][1]})
            except Exception as e:
                out["sweep"].append({"v": v_c, "T_mission": None, "why": str(e)})
        feas = [r for r in out["sweep"] if r["T_mission"] is not None]
        if feas:
            best = max(feas, key=lambda r: r["T_mission"])
            out["best"] = best
        try:
            ph = fly(v_sel, to)
            out["phases"] = [{"name": "take-off", "t": to[0], "q": to[2], "v": 1.2 * v_stall}] + \
                [{"name": n, "t": t, "q": q, "v": v} for n, t, q, v in ph]
            out["T_mission"] = ph[2][1]
        except Exception as e:
            out["errors"].append(f"cruise_speed = {v_sel:g} m/s not feasible: {e}")
        sco = out["score"]
        sco["v_stall"] = v_stall
        sco["v_min_flight"] = v_stall + init.dv_stall_margin
        sco["f_stall"] = float(1 / (1 + np.exp(6 * (v_stall - 9.5))))
        sco["f_TO"] = float(1 / (1 + np.exp(to[1] - 45)))
        if "T_mission" in out and cost:
            with contextlib.redirect_stdout(io.StringIO()):
                sco["score"] = float(sc.calc_score(out["T_mission"], cost, v_stall, to[1]))
print(json.dumps(out, default=float))
"""


def run_mission(repo, request):
    """request: {"dv": {...}, "cruise_speed": m/s} -> result dict."""
    try:
        res = subprocess.run([sys.executable, "-B", "-c", MISSION_CODE, repo, json.dumps(request)],
                             capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return {"errors": ["mission run timed out"]}
    if res.returncode != 0:
        tail = res.stderr.strip().splitlines()
        return {"errors": [tail[-1] if tail else "unknown error"]}
    return json.loads(res.stdout)
