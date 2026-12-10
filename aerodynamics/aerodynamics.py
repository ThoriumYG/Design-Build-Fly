# aerodynamics.py
"""
=============================================================================
 AERODYNAMICS  (TUM Design/Build/Fly WS 2026/27)
=============================================================================

HOW THIS FILE WORKS
-------------------
Settings      AeroSettings + configure(): how the calculation is run
              (XFOIL path, panel counts, alpha range, ...). MUST be called once
              before any output below is used.
Model         AeroModel: the wing (wing_creation.Wing), its lifting-line
              geometry, XFOIL polars and lifting-line results for ONE design.
              Built once per design and cached; every output reads from it.
Part A        OUTPUTS the other teams call. Keep NAME, ARGUMENT, RETURN TYPE
              and UNIT exactly as they are.
Part B        Calculation steps (lecture equations) and wrappers around the model.
Demo          python -m aerodynamics.aerodynamics [--xfoil PATH] [--no-plot]

USAGE
-----
    from aerodynamics import aerodynamics as aero
    aero.configure(aero.AeroSettings(xfoil_path=r"C:\\xfoil\\xfoil.exe", n_llt_panels=30))
    S = aero.wing_area(design_variables)          # builds the wing (no XFOIL)
    CL, CD = aero.CLCD_polar(design_variables)    # XFOIL + LLT sweep, first time only

WHEN IS WHAT COMPUTED (each at most once per wing design)
------------------------------------------------------------
  Wing + LLT geometry        first output call for that design
  XFOIL polars at speed v    first time a value at v is needed (disk cache in
                             polar_cache/, XFOIL only runs on a cache miss)
  sweep / CL_max / polar     first call of an output that needs them
  lift distribution (v, CL)  first call for that (v, CL)
  prepare(dv) does the expensive part up front.

The cache key is the wing design variables only (WING_KEYS). Changing mass,
battery, speeds, ... never rebuilds the wing.

SCOPE (current)
---------------
Main wing only in the lifting line. Parasite drag of other parts (fuselage,
tail, gear, boom) can be added as optional DragComponent's in AeroSettings;
none are active by default. The aircraft has an all-moving wing: a later trim
step will set the wing incidence; for now the wing angle of attack is free and
CL_max is the untrimmed wing value. Tail lift, NP_position and static_margin
are not implemented yet.

WHAT WE NEED FROM OTHER TEAMS (call these, never copy numbers)
--------------------------------------------------------------
  structures.aircraft_mass(design_variables)   [kg]   -> needed CL in flight
  structures.CG_position(design_variables)     [m]    -> static margin
  init.v_recon, init.rho, init.nu              fixed RFP / environment values
  design_variables["max_velocity"]             [m/s]  max-speed load case

WHAT WE GIVE TO OTHER TEAMS (Part A)
------------------------------------
  wing_area, CL_max, CLCD_polar              -> Performance
  wing_planform, lift_dist_stall_speed,
  lift_dist_max_speed                        -> Structures
  NP_position, static_margin                 -> stability check (RFP SM >= 18 %)

Units: SI (m, kg, s, N, rad) unless a name says otherwise (_deg).
Status words: NotImplementedError = not done yet, nobody can use it.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy.optimize import brentq

import initializations as init
from aerodynamics.lifting_line import FlightCondition, LiftingLineSolver, LLTGeometry, TabulatedSections
from aerodynamics.wing_creation import Wing
from aerodynamics.xfoil_interface import (PolarDatabase, PolarGrid, XfoilRunner, XfoilSettings,
                                          re_samples, wing_airfoils, wing_polars, wing_stations,
                                          xfoil_settings_for)
from structure import structures

HERE = Path(__file__).resolve().parent
ALPHA_SWEEP_STEP = 0.5   # step of the automatic wing alpha sweep [deg]


# ============================================================================
# SETTINGS (call configure() before anything else)
# ============================================================================
@dataclass(frozen=True)
class DragComponent:
    """Optional parasite-drag term added to the wing polar in CLCD_polar.
    cd0(design_variables, model) -> CD0 of this part, referenced to the wing
    area model.S [-]. Example:
        DragComponent("fuselage", lambda dv, m: 0.12 * 0.0045 / m.S)"""
    name: str
    cd0: Callable[[dict, "AeroModel"], float]


@dataclass(frozen=True)
class AeroSettings:
    """How the aerodynamic calculation is run. Not design variables."""
    xfoil_path: str                          # XFOIL executable, required
    n_wing_panels: int = 20                  # stations of Wing.table (Wing(n_panels=...))
    n_llt_panels: int = 30                   # lifting-line panels (control points)
    n_re: int = 6                            # XFOIL Reynolds numbers per flight speed
    re_floor: float = 3e4                    # lower Re limit for XFOIL (tiny tip chords)
    # Wing angle-of-attack sweep [deg], ascending. None = automatic, relative to
    # the root airfoil's zero-lift angle: alpha_L0 - 1 ... min(alpha_L0 + 21,
    # xfoil.alpha_max) in 0.5 steps.
    alphas_deg: tuple | None = None
    # XFOIL template: ncrit, alpha_step, alpha_max, panels, iterations. alpha_start
    # and alpha_min are set per airfoil from its zero-lift angle (xfoil_settings_for).
    xfoil: XfoilSettings = field(default_factory=lambda: XfoilSettings(
        alpha_min=-6, alpha_max=18, alpha_step=0.5, ncrit=init.ncrit))
    # XFOIL runs down to alpha_L0 - this margin [deg]. None = |wing tip twist| + 1.5
    # (the sweep starts at alpha_L0 - 1, the tip sits |twist| lower).
    xfoil_margin_below_L0: float | None = None
    xfoil_workers: int = 4                   # parallel XFOIL processes
    cache_dir: Path | None = HERE / "polar_cache"   # None = memory cache only
    polar_velocity: float = init.v_recon     # speed at which CLCD_polar / CL_max are built [m/s]
    cd0_components: tuple = ()               # DragComponent's, empty = wing only
    verbose: bool = False                    # print XFOIL activity

    def __post_init__(self):
        if not self.xfoil_path:
            raise ValueError("AeroSettings.xfoil_path is required")
        if self.alphas_deg is not None:
            a = np.asarray(self.alphas_deg, float)
            if len(a) < 3 or np.any(np.diff(a) <= 0):
                raise ValueError("alphas_deg must be ascending with >= 3 values")
        if not all(isinstance(c, DragComponent) for c in self.cd0_components):
            raise TypeError("cd0_components must contain DragComponent objects")


_SETTINGS: AeroSettings | None = None
_DB: PolarDatabase | None = None
_MODELS: dict[tuple, "AeroModel"] = {}


def configure(aero_settings: AeroSettings):
    """Set the run settings. Must be called before any output is used.
    Calling it again replaces the settings and clears all cached models."""
    global _SETTINGS, _DB
    if not isinstance(aero_settings, AeroSettings):
        raise TypeError("configure() expects an AeroSettings object")
    runner = XfoilRunner(aero_settings.xfoil_path, max_workers=aero_settings.xfoil_workers)
    _DB = PolarDatabase(runner, aero_settings.xfoil, cache_dir=aero_settings.cache_dir,
                        verbose=aero_settings.verbose)
    _SETTINGS = aero_settings
    _MODELS.clear()


def settings() -> AeroSettings:
    if _SETTINGS is None:
        raise RuntimeError("Aerodynamics is not configured: call "
                           "aerodynamics.configure(AeroSettings(xfoil_path=...)) first.")
    return _SETTINGS


def polar_database() -> PolarDatabase:
    settings()
    return _DB


def clear_cache():
    """Forget all wing models (the XFOIL polar cache on disk is kept)."""
    _MODELS.clear()


# ============================================================================
# XFOIL -> LIFTING LINE BRIDGE
# ============================================================================
#     wing ──► geometry_from_wing ──► LLTGeometry ─────────────────────┐
#       │                                  │ chord at control points   │
#       │                                  ▼                           ▼
#       └──► wing_polars(db, re_samples(Re_cp)) ──► sections_from_polars ──► TabulatedSections
#
# n_panels in geometry_from_wing sets the number of lifting-line control
# points. It is independent of the number of stations in wing.table.
def geometry_from_wing(wing, n_panels: int = 40, spacing: str = "cosine") -> LLTGeometry:
    t = wing.table
    return LLTGeometry.from_stations(t["y_offset"], t["chord_length"], t["twist"],
                                     n_panels=n_panels, spacing=spacing)


def sections_from_polars(geom: LLTGeometry, stations: pd.DataFrame,
                         polars: dict[str, PolarGrid], condition: FlightCondition,
                         re_floor: float = 3e4) -> TabulatedSections:
    """One polar row per control point: Re from the local chord, airfoil
    blended linearly in y between the bracketing stations of `stations`."""
    ys = stations["y"].to_numpy(float)
    keys = stations["airfoil_key"].to_numpy()
    half = ys.min() >= -1e-12
    yq = np.abs(geom.y_cp) if half else geom.y_cp
    re_cp = np.maximum(condition.reynolds(geom.chord), re_floor)

    alpha = next(iter(polars.values())).alpha
    if any(not np.array_equal(p.alpha, alpha) for p in polars.values()):
        raise ValueError("All polars must share one alpha grid (same XfoilSettings).")

    rows = {k: [] for k in ("cl", "cd", "cm")}
    labels = []
    for y, re in zip(yq, re_cp):
        if len(ys) == 1:
            a = b = 0
            w = 0.0
        else:
            j = int(np.clip(np.searchsorted(ys, y), 1, len(ys) - 1))
            a, b = j - 1, j
            w = float(np.clip((y - ys[a]) / (ys[b] - ys[a]), 0.0, 1.0))
        pa = polars[keys[a]].at_re(re)
        if keys[a] == keys[b] or w == 0.0:
            for k in rows:
                rows[k].append(getattr(pa, k))
            labels.append(pa.airfoil_name)
        else:
            pb = polars[keys[b]].at_re(re)
            for k in rows:
                rows[k].append((1 - w) * getattr(pa, k) + w * getattr(pb, k))
            labels.append(f"{1 - w:.2f}*{pa.airfoil_name}+{w:.2f}*{pb.airfoil_name}")
    return TabulatedSections(alpha, np.array(rows["cl"]), np.array(rows["cd"]),
                             np.array(rows["cm"]), condition=condition, re=re_cp, labels=labels)


def build_sections(wing, geom: LLTGeometry, db: PolarDatabase, condition: FlightCondition,
                   n_re: int = 5, re_floor: float = 3e4,
                   xfoil_settings: dict[str, XfoilSettings] | None = None):
    """Run (or fetch from cache) XFOIL for the Re range this wing sees at this
    flight condition and return (TabulatedSections, polars).
    xfoil_settings: {airfoil_key: XfoilSettings} (xfoil_settings_for); None = db default."""
    re_values = re_samples(condition.reynolds(geom.chord), n_re=n_re, re_floor=re_floor)
    polars = wing_polars(wing, db, re_values, xfoil_settings)
    stations = wing_stations(wing, condition.velocity, condition.nu)
    return sections_from_polars(geom, stations, polars, condition, re_floor), polars


# ============================================================================
# MODEL (one per wing design, cached)
# ============================================================================
# design variable key -> Wing() argument
WING_KEYS = {
    "wing_root_chord": "root_chord",        # [m]
    "wing_span": "wing_span",               # [m]
    "wing_taper_ratio": "taper_ratio",      # [-]
    "wing_ellipticity": "ellipticity",      # [-]
    "wing_tip_twist": "tip_twist",          # [deg]
    "wing_spar_position": "spar_position",  # [% chord]
    "wing_NACA": "NACA",                    # 4-digit string
}


def wing_kwargs(design_variables) -> dict:
    """Wing() arguments taken from the design variables."""
    missing = [k for k in WING_KEYS if k not in design_variables]
    if missing:
        raise KeyError(f"design_variables is missing wing keys {missing} "
                       f"(see analysis_and_optimization/baseline_design.py)")
    out = {}
    for dv_key, arg in WING_KEYS.items():
        v = design_variables[dv_key]
        if arg == "NACA":
            out[arg] = f"{v:04d}" if isinstance(v, (int, np.integer)) else str(v)
        else:
            out[arg] = float(v)
    return out


class AeroModel:
    """Everything aerodynamic about ONE wing design. Expensive results are
    computed the first time they are asked for and then kept."""

    def __init__(self, wing_args: dict, aero_settings: AeroSettings, db: PolarDatabase):
        self.wing_args = dict(wing_args)
        self.settings = aero_settings
        self._db = db
        self.wing = Wing(**wing_args, n_panels=aero_settings.n_wing_panels)
        self.geom = geometry_from_wing(self.wing, n_panels=aero_settings.n_llt_panels)

        # alpha ranges placed around the airfoils' zero-lift angles
        specs = wing_airfoils(self.wing)
        root_key = wing_stations(self.wing, 1.0)["airfoil_key"].iloc[0]
        self.alpha_L0 = specs[root_key].alpha_L0_thin()     # root section [deg]
        margin = aero_settings.xfoil_margin_below_L0
        if margin is None:
            margin = abs(self.wing.tip_twist) + 1.5
        self.xfoil_settings = xfoil_settings_for(specs, aero_settings.xfoil, margin)
        if aero_settings.alphas_deg is not None:
            self.alphas_deg = tuple(aero_settings.alphas_deg)
        else:
            start = np.floor((self.alpha_L0 - 1.0) / ALPHA_SWEEP_STEP) * ALPHA_SWEEP_STEP
            end = min(self.alpha_L0 + 21.0, aero_settings.xfoil.alpha_max)
            self.alphas_deg = tuple(np.round(
                np.arange(start, end + 1e-9, ALPHA_SWEEP_STEP), 6))

        self._solvers: dict[float, tuple] = {}     # v -> (solver, sections, polars)
        self._sweeps: dict[float, tuple] = {}      # v -> (table, results)
        self._points: dict[tuple, object] = {}     # (v, CL) -> LLTResult

    # --- geometry (cheap) ---------------------------------------------------
    # The lifting-line geometry defines S, so CL * q * S is exactly the LLT lift.
    @property
    def S(self) -> float:
        return self.geom.area

    @property
    def span(self) -> float:
        return self.geom.span

    @property
    def AR(self) -> float:
        return self.geom.aspect_ratio

    @property
    def mac(self) -> float:
        return self.geom.mac

    @staticmethod
    def condition(v) -> FlightCondition:
        return FlightCondition(velocity=float(v), nu=init.nu, rho=init.rho)

    # --- XFOIL + solver per flight speed -------------------------------------
    def solver(self, v) -> LiftingLineSolver:
        return self._solver_entry(v)[0]

    def polars(self, v) -> dict[str, PolarGrid]:
        return self._solver_entry(v)[2]

    def _solver_entry(self, v):
        key = round(float(v), 6)
        if key not in self._solvers:
            s = self.settings
            sections, polars = build_sections(self.wing, self.geom, self._db, self.condition(v),
                                              n_re=s.n_re, re_floor=s.re_floor,
                                              xfoil_settings=self.xfoil_settings)
            self._solvers[key] = (LiftingLineSolver(self.geom, sections), sections, polars)
        return self._solvers[key]

    # --- angle of attack sweep ------------------------------------------------
    def sweep(self, v) -> tuple[pd.DataFrame, list]:
        """(table, results) over self.alphas_deg at speed v. Table columns:
        alpha_deg, CL, CDi, CDp, CD, Cm, e, L/D, lift_N, converged,
        n_out_of_range, valid (= converged and every station inside the polar data)."""
        key = round(float(v), 6)
        if key not in self._sweeps:
            table, results = self.solver(v).sweep(self.alphas_deg, self.condition(v))
            table["L/D"] = table["CL"] / table["CD"]
            table["lift_N"] = [r.lift for r in results]
            table["valid"] = table["converged"] & (table["n_out_of_range"] == 0)
            self._sweeps[key] = (table, results)
        return self._sweeps[key]

    def _attached_branch(self, v) -> np.ndarray:
        """Row indices of the valid sweep points from low alpha up to CL_max,
        with CL strictly increasing (pre-stall branch)."""
        table, _ = self.sweep(v)
        t = table[table["valid"]]
        if t.empty:
            raise RuntimeError(f"No converged, in-range lifting-line points at v = {v} m/s")
        a_max = t.at[t["CL"].idxmax(), "alpha_deg"]
        t = t[t["alpha_deg"] <= a_max]
        keep, best = [], -np.inf
        for i, cl in zip(t.index, t["CL"]):
            if cl > best:
                keep.append(i)
                best = cl
        return np.array(keep)

    def CL_max(self, v) -> float:
        """Highest valid wing CL of the sweep at speed v (untrimmed)."""
        table, _ = self.sweep(v)
        return float(table.loc[self._attached_branch(v)[-1], "CL"])

    def alpha_CL_max(self, v) -> float:
        table, _ = self.sweep(v)
        return float(table.loc[self._attached_branch(v)[-1], "alpha_deg"])

    def wing_polar(self, v) -> tuple[np.ndarray, np.ndarray]:
        """Wing drag polar (CL, CD = CDi + CDp), CL ascending from ~0 to CL_max."""
        table, _ = self.sweep(v)
        rows = self._attached_branch(v)
        cl = table.loc[rows, "CL"].to_numpy()
        first = max(0, int(np.searchsorted(cl, 0.0)) - 1)   # last point with CL <= 0
        rows = rows[first:]
        return table.loc[rows, "CL"].to_numpy(float), table.loc[rows, "CD"].to_numpy(float)

    # --- single operating point -----------------------------------------------
    def solve_for_CL(self, CL, v):
        """LLTResult at speed v with wing lift coefficient CL (alpha found with
        brentq between the bracketing sweep points). CL above CL_max(v) is
        clipped to CL_max(v) with a warning."""
        key = (round(float(v), 6), round(float(CL), 8))
        if key in self._points:
            return self._points[key]
        table, results = self.sweep(v)
        rows = self._attached_branch(v)
        cls = table.loc[rows, "CL"].to_numpy()
        if CL >= cls[-1]:
            if CL > cls[-1] * (1 + 1e-6):
                warnings.warn(f"CL = {CL:.4f} is above the wing CL_max = {cls[-1]:.4f} at "
                              f"v = {v:.2f} m/s; using CL_max.")
            res = results[rows[-1]]
        elif CL < cls[0]:
            raise ValueError(f"CL = {CL:.4f} is below the sweep range (min {cls[0]:.4f}); "
                             "extend AeroSettings.alphas_deg downwards")
        else:
            j = int(np.searchsorted(cls, CL))            # cls[j-1] < CL <= cls[j]
            lo, hi = results[rows[j - 1]], results[rows[j]]
            if np.isclose(hi.CL, CL, rtol=0, atol=1e-10):
                res = hi
            else:
                solver, cond = self.solver(v), self.condition(v)
                alpha = brentq(lambda a: solver.solve(a, cond, gamma0=lo.gamma).CL - CL,
                               lo.alpha_deg, hi.alpha_deg, xtol=1e-8)
                res = solver.solve(alpha, cond, gamma0=lo.gamma)
            if not res.converged:
                warnings.warn(f"Lifting line not converged at v = {v} m/s, CL = {CL:.4f}")
        self._points[key] = res
        return res

    def lift_distribution(self, v, CL) -> tuple[np.ndarray, np.ndarray]:
        """Half-span lift per unit span at speed v and wing CL.
        Returns (y [m] root->tip, lift_per_span [N/m]). The root point (y = 0)
        takes the value of the innermost control point; the tip (y = b/2) is 0."""
        sp = self.solve_for_CL(CL, v).spanwise()
        sp = sp[sp["y"] > 0].sort_values("y")
        y = np.concatenate([[0.0], sp["y"].to_numpy(), [self.span / 2]])
        lps = sp["lift_per_span"].to_numpy()
        return y, np.concatenate([[lps[0]], lps, [0.0]])


def get_model(design_variables) -> AeroModel:
    """The cached AeroModel for this wing design (built on first use)."""
    s = settings()
    args = wing_kwargs(design_variables)
    key = tuple(args[a] for a in WING_KEYS.values())
    if key not in _MODELS:
        _MODELS[key] = AeroModel(args, s, _DB)
    return _MODELS[key]


def prepare(design_variables) -> AeroModel:
    """Build the model and run XFOIL + the sweep at polar_velocity now,
    instead of on the first output call."""
    model = get_model(design_variables)
    model.sweep(settings().polar_velocity)
    return model


# ============================================================================
# PART A - OUTPUTS (other teams call these)
# ============================================================================
def wing_area(design_variables):
    """Wing reference area S.  Returns float [m^2].  Used by: Performance, Structures."""
    return get_model(design_variables).S


def CL_max(design_variables):
    """Highest lift coefficient of the wing at AeroSettings.polar_velocity.
    Returns float [-].  Used by: Performance (stall speed, f_stall, take-off).
    NOTE: untrimmed wing value. The RFP recalculates v_stall trimmed (C_M = 0)
    with XFLR5; trim with the all-moving wing comes later."""
    return get_model(design_variables).CL_max(settings().polar_velocity)


def CLCD_polar(design_variables):
    """Drag polar of the aircraft: CD for each CL.
    Returns tuple (CL_values, CD_values): two numpy arrays, CL ascending,
    from ~0 up to CL_max. CD = wing (induced + profile, lifting line) + the
    optional DragComponent's in AeroSettings.cd0_components.
    Used by: Performance (drag in every mission phase)."""
    return aircraft_polar(design_variables)


def wing_planform(design_variables):
    """Wing geometry for Structures.
    Returns dict: wing_span [m], wing_inner_chord [m], wing_taper_ratio [-],
    wing_ellipticity [-], wing_NACA [int], wing_washout [rad],
    wing_spar_pos [-, fraction of chord]."""
    w = get_model(design_variables).wing
    return {
        "wing_span": w.wing_span,
        "wing_inner_chord": w.root_chord,
        "wing_taper_ratio": w.taper_ratio,
        "wing_ellipticity": w.ellipticity,
        "wing_NACA": int(w.NACA),
        "wing_washout": math.radians(w.tip_twist),
        "wing_spar_pos": w.spar_position,
    }


def lift_dist_stall_speed(design_variables):
    """Lift along the half span at stall speed (wing at CL_max, lift = weight).
    Returns tuple (y [m] root->tip, lift_per_span [N/m]).  Used by: Structures."""
    m = structures.aircraft_mass(design_variables)
    S = wing_area(design_variables)
    v_s = stall_speed(m, S, CL_max(design_variables))
    return lift_distribution(design_variables, v_s)


def lift_dist_max_speed(design_variables):
    """Lift along the half span at max_velocity (lift = weight). Same format as above.
    Used by: Structures (bending + torsion at 25 m/s)."""
    return lift_distribution(design_variables, design_variables["max_velocity"])


def NP_position(design_variables):
    """Neutral point x_NP from the wing root leading edge [m], + = towards tail.
    Status: NotImplementedError (XFLR5 stability analysis)."""
    raise NotImplementedError("Aerodynamics: NP_position")


def static_margin(design_variables):
    """Static margin [-] (0.18 = 18 %). RFP: must be >= 0.18.
    SM = (x_NP - x_CG) / c_mac, with x_CG from Structures and c_mac of the
    actual (elliptic-tapered) planform from the lifting-line geometry."""
    c_mac = get_model(design_variables).mac
    return (NP_position(design_variables) - structures.CG_position(design_variables)) / c_mac


# ============================================================================
# PART B - CALCULATION STEPS (equations from the lecture / textbook)
# ============================================================================
# Geometry (S, AR, MAC), Reynolds numbers, section polars and the wing sweep
# all come from the AeroModel: get_model(dv).S / .AR / .mac / .polars(v) / .sweep(v)

# --- step 1: lift -------------------------------------------------------------
def required_lift_coefficient(m, S, v, rho=init.rho, load_factor=1.0):
    """CL needed to carry n * m * g:  CL = 2 n m g / (rho v^2 S)  [-]."""
    return 2.0 * load_factor * m * init.g / (rho * v**2 * S)


def lift_distribution(design_variables, v):
    """Spanwise lift (y, lift per span) at airspeed v with lift = weight.
    Check: 2 * integral over the half span equals m * g."""
    model = get_model(design_variables)
    m = structures.aircraft_mass(design_variables)
    CL = required_lift_coefficient(m, model.S, v)
    return model.lift_distribution(v, CL)


# --- step 2: drag -------------------------------------------------------------
def cd0_breakdown(design_variables) -> dict:
    """{name: CD0} of the optional DragComponent's (referenced to wing area)."""
    model = get_model(design_variables)
    return {c.name: float(c.cd0(design_variables, model)) for c in settings().cd0_components}


def zero_lift_drag_coefficient(design_variables):
    """Sum of the optional DragComponent's (parts other than the wing; the
    wing's profile drag is already in the lifting-line polar)."""
    return sum(cd0_breakdown(design_variables).values())


def aircraft_polar(design_variables):
    """Whole-aircraft polar CD(CL) = wing (CDi + CDp) + sum of DragComponent CD0.
    Returns (CL, CD) numpy arrays, CL ascending."""
    CL, CD_wing = get_model(design_variables).wing_polar(settings().polar_velocity)
    return CL, CD_wing + zero_lift_drag_coefficient(design_variables)


# --- step 3: stall --------------------------------------------------------------
def stall_speed(m, S, CL_max_value, rho=init.rho):
    """v_stall = sqrt(2 m g / (rho S CL_max))  [m/s]. RFP formula for f_stall."""
    return math.sqrt(2.0 * m * init.g / (rho * S * CL_max_value))


# ============================================================================
# DEMO: text report and plots for one design
# ============================================================================
def _header(text):
    print(f"\n{'=' * 78}\n{text}\n{'=' * 78}")


def report(model: AeroModel, v=None, alpha_spanwise=5.0):
    """Print geometry, XFOIL summaries, the sweep and the spanwise loading."""
    v = settings().polar_velocity if v is None else v
    w = model.wing
    _header("1. Wing geometry")
    print(f"span b = {w.wing_span:.3f} m, S = {w.area():.4f} m^2 (LLT {model.S:.4f}), "
          f"AR = {model.AR:.2f}, MAC = {w.cmac:.4f} m, NACA {w.NACA}")
    print(w.table[["y_offset", "chord_length", "twist"]].round(4).to_string(index=False))

    _header(f"2. XFOIL section polars (V = {v} m/s)")
    cols = ["Re", "cl_max", "alpha_cl_max", "cl_max_is_peak", "cl_alpha_per_rad",
            "alpha_L0", "cd_min", "ld_max", "alpha_ld_max"]
    for grid in model.polars(v).values():
        print(grid)
        print(grid.summary()[cols].round(4).to_string(index=False))
    print("polar database:", model._db.stats)

    _header("3. Nonlinear lifting-line sweep")
    table, results = model.sweep(v)
    cols = ["alpha_deg", "CL", "CDi", "CDp", "CD", "L/D", "Cm", "e", "lift_N",
            "converged", "n_out_of_range", "method"]
    print(table[cols].round(5).to_string(index=False))

    _header("4. Wing performance summary")
    t = table[table["valid"]]
    lin = t[(t["alpha_deg"] >= -2) & (t["alpha_deg"] <= 6)]
    slope, icpt = np.polyfit(lin["alpha_deg"], lin["CL"], 1)
    i_ld = t["L/D"].where(t["CL"] > 0).idxmax()
    clmax = model.CL_max(v)
    print(f"CL_alpha          = {slope:.4f} /deg ({np.degrees(slope):.3f} /rad)")
    print(f"alpha_L0          = {-icpt / slope:.2f} deg")
    print(f"CL_max            = {clmax:.4f} at alpha = {model.alpha_CL_max(v):.1f} deg"
          f"  (lift {clmax * model.condition(v).q * model.S:.2f} N at {v} m/s)")
    print(f"(L/D)_max         = {t.at[i_ld, 'L/D']:.2f} at alpha = {t.at[i_ld, 'alpha_deg']:.1f} deg, "
          f"CL = {t.at[i_ld, 'CL']:.4f}")
    for r in results:
        for msg in r.warnings:
            print(f"  alpha {r.alpha_deg:5.1f}: {msg}")

    _header(f"5. Spanwise loading at alpha = {alpha_spanwise} deg (half span)")
    res = min(results, key=lambda r: abs(r.alpha_deg - alpha_spanwise))
    sp = res.spanwise()
    sp = sp[sp["y"] >= 0]
    print(f"CL = {res.CL:.4f}, CDi = {res.CDi:.5f}, CDp = {res.CDp:.5f}, e = {res.e:.3f}")
    cols = ["y", "chord", "twist_deg", "alpha_i_deg", "alpha_eff_deg", "cl", "cd",
            "lift_per_span", "in_range"]
    print(sp[cols].round(4).to_string(index=False))
    return res


def plot(model: AeroModel, v=None, alpha_spanwise=5.0):
    """Section polars, wing CL/drag polar/L-D and the spanwise loading."""
    import matplotlib.pyplot as plt

    v = settings().polar_velocity if v is None else v
    table, results = model.sweep(v)
    res = min(results, key=lambda r: abs(r.alpha_deg - alpha_spanwise))
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    fig.suptitle(f"Wing NACA {model.wing.NACA}, b = {model.span:.2f} m, V = {v} m/s")

    for grid in model.polars(v).values():
        for i, re in enumerate(grid.re):
            m = grid.converged[i]
            lbl = f"{grid.airfoil_name} Re {re:.3g}"
            ax[0, 0].plot(grid.alpha[m], grid.cl[i, m], label=lbl)
            ax[0, 1].plot(grid.cd[i, m], grid.cl[i, m], label=lbl)
    ax[0, 0].set(title="XFOIL: section cl vs alpha", xlabel="alpha [deg]", ylabel="cl")
    ax[0, 1].set(title="XFOIL: section drag polar", xlabel="cd", ylabel="cl")
    ax[0, 0].legend(fontsize=7)

    ok = table["valid"]
    a = ax[0, 2]
    a.plot(table["alpha_deg"], table["CL"], "-", color="C0")
    a.plot(table.loc[ok, "alpha_deg"], table.loc[ok, "CL"], "o", ms=3, color="C0",
           label="converged, in range")
    a.plot(table.loc[~ok, "alpha_deg"], table.loc[~ok, "CL"], "x", color="C3",
           label="stalled / unconverged")
    a.set(title="Wing CL vs alpha (LLT)", xlabel="alpha [deg]", ylabel="CL")
    a.legend(fontsize=8)

    a = ax[1, 0]
    a.plot(table["CD"], table["CL"], "-o", ms=3, label="CD total")
    a.plot(table["CDi"], table["CL"], "--", label="CDi (induced)")
    a.plot(table["CDp"], table["CL"], ":", label="CDp (profile)")
    a.set(title="Wing drag polar", xlabel="CD", ylabel="CL")
    a.legend(fontsize=8)

    a = ax[1, 1]
    a.plot(table["alpha_deg"], table["L/D"], "-o", ms=3)
    a.set(title="Wing L/D", xlabel="alpha [deg]", ylabel="L/D")

    sp = res.spanwise()
    half_b = model.span / 2
    y = np.linspace(-half_b, half_b, 200)
    a = ax[1, 2]
    a.plot(sp["y"], sp["lift_per_span"], "-o", ms=3, label="LLT L'(y)")
    a.plot(y, 4 * res.lift / (np.pi * model.span) * np.sqrt(1 - (y / half_b) ** 2), "k--",
           label="elliptic, same L")
    a.set(title=f"Spanwise loading, alpha = {res.alpha_deg:.1f} deg",
          xlabel="y [m]", ylabel="lift per span [N/m]")
    a2 = a.twinx()
    a2.plot(sp["y"], sp["cl"], color="C2", alpha=0.7, label="local cl")
    a2.plot(sp["y"], sp["alpha_i_deg"], color="C1", alpha=0.7, label="alpha_i [deg]")
    a2.set_ylabel("cl  /  alpha_i [deg]")
    h1, l1 = a.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower center")

    for a in ax.flat:
        a.grid(True, alpha=0.3)
    fig.tight_layout()
    plt.show()


def main(argv=None):
    """Report (and plot) BASELINE_DESIGN with AERO_SETTINGS from baseline_design.py."""
    import argparse
    from dataclasses import replace

    from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN

    p = argparse.ArgumentParser(description="Aerodynamic report for BASELINE_DESIGN")
    p.add_argument("--xfoil", help="override AERO_SETTINGS.xfoil_path")
    p.add_argument("--no-plot", action="store_true", help="skip the matplotlib figure")
    args = p.parse_args(argv)

    run_settings = AERO_SETTINGS if args.xfoil is None else replace(AERO_SETTINGS, xfoil_path=args.xfoil)
    configure(replace(run_settings, verbose=True))
    model = prepare(BASELINE_DESIGN)
    report(model)
    if not args.no_plot:
        plot(model)
    return model


if __name__ == "__main__":
    # Run through the package module, so AeroSettings in baseline_design.py and
    # here are the same class (python -m loads this file a second time as __main__).
    from aerodynamics import aerodynamics as _aero

    _aero.main()
# --- step 6: stability ---------------------------------------------------------

def neutral_point_from_polar(x_CG, c_mac, dCM_dCL):
    """Neutral point position [m] from the pitching moment
    gradient with respect to the aircraft lift coefficient.
    Pitching moment must be referenced to the CG,
    with positive moment being nose-up."""

    return x_CG - c_mac * dCM_dCL

def neutral_point(CM_alpha_W, CM_alpha_fus, CM_alpha_HT, CL_alpha_W, CL_alpha_HT, c_mac):
    """Neutral point position [m] using the pitching moment
    and lift derivatives of the individual aircraft components.
    Moment terms follow the sign convention of the lecture equation."""

    return c_mac * ((CM_alpha_W - CM_alpha_fus + CM_alpha_HT)/ (CL_alpha_W + CL_alpha_HT))


def neutral_point_expanded(CL_alpha_W, x_AC_W, CM_alpha_fus, CL_alpha_HT_isolated, x_AC_HT,
                           q_HT_over_q, dalpha_HT_dalpha, S_HT, S, c_mac):
    """Neutral point position [m] using individual aerodynamic
    centre positions, lift-curve slopes, tail dynamic pressure
    ratio and downwash correction."""

    CL_alpha_HT = (q_HT_over_q * dalpha_HT_dalpha * (S_HT / S) * CL_alpha_HT_isolated)

    return (CL_alpha_W * x_AC_W - CM_alpha_fus * c_mac + CL_alpha_HT * x_AC_HT) / (CL_alpha_W + CL_alpha_HT)

"""
Variable conventions for neutral point calculation:
----------------------------------------------------------------------------
CM_alpha_W           Wing pitching moment contribution             [1/rad]
CM_alpha_fus         Fuselage pitching moment derivative          [1/rad]
CM_alpha_HT          Tail pitching moment contribution             [1/rad]
CL_alpha_W           Wing lift-curve slope                        [1/rad]
CL_alpha_HT          Effective tail lift-curve slope              [1/rad]
CL_alpha_HT_isolated Isolated tail lift-curve slope               [1/rad]
x_AC_W               Wing aerodynamic centre position            [m]
x_AC_HT              Tail aerodynamic centre position            [m]
q_HT_over_q          Tail-to-freestream dynamic pressure ratio     [-]
dalpha_HT_dalpha     Tail AoA gradient (1 - downwash gradient)     [-]
S_HT                 Horizontal tail reference area               [m^2]
S                    Wing reference area                          [m^2]
c_mac                Wing mean aerodynamic chord                  [m]
x_NP                 Aircraft neutral point position              [m]

All longitudinal positions share the wing root leading edge as
their reference origin, positive towards the tail.
Moment contributions follow the lecture equation's sign convention.
"""
