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
  XFOIL polars               ONE Re grid per wing for all speeds: the lattice
                             10^(k/re_per_decade) covering v_envelope_min..
                             v_envelope_max (9.5..25 m/s), grown automatically
                             when a speed outside is needed (disk cache in
                             polar_cache/, XFOIL only runs on a cache miss)
  sweep at speed v           first time a value at v is needed (lifting line on
                             the Re grid; every control point at its own Re)
  stall point (mass m)       CL_max(dv) / stall_point(dv): fixed-point iteration
                             v_stall = sqrt(2mg / (rho S CL_max(v_stall))), from
                             v_envelope_min, to within stall_tol (0.1 m/s)
  lift distribution (v, CL)  first call for that (v, CL)
  prepare(dv) does the expensive part up front.

REYNOLDS LABELS
---------------
Wing polars are labelled by Re_ref = V * c_MAC / nu (c_MAC of the lifting-line
geometry): wing_polar_family(dv) / polar_family_summary(dv). CLCD_polar is the
single polar at polar_velocity (20 m/s); CL_max is the value at stall Re.

The cache key is the wing design variables only (WING_KEYS). Changing mass,
battery, speeds, ... never rebuilds the wing.

SCOPE (current)
---------------
Main wing only in the lifting line. Parasite drag of other parts (fuselage,
tail, gear, boom) can be added as optional DragComponent's in AeroSettings;
none are active by default. The aircraft has an all-moving wing: a later trim
step will set the wing incidence; for now the wing angle of attack is free and
CL_max is the untrimmed wing value. Tail lift is not implemented yet.
NP_position is wing only (neutral_point with no tail and no fuselage term):
the V-tail, modelled as projected horizontal + vertical tailplanes, still has
to be added, so static_margin is not meaningful yet.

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
                                          re_lattice, wing_airfoils, wing_polars, wing_stations,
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
    # XFOIL Re grid: one per wing, on the lattice 10^(k / re_per_decade)
    # (xfoil_interface.re_lattice), covering every control point from
    # v_envelope_min to v_envelope_max. It grows automatically when a speed
    # outside is needed (stall iteration below v_envelope_min, max_velocity > ...).
    re_per_decade: int = 8                   # lattice density: Re step ratio 10^(1/8) = 1.33
    re_floor: float = 3e4                    # lower Re limit for XFOIL (tiny tip chords)
    v_envelope_min: float = init.v_stall_ref  # starting envelope, low end [m/s]
    v_envelope_max: float = init.v_max_min    # starting envelope, high end [m/s]
    n_re_ref: int = 5                        # wing polars in wing_polar_family (default labels)
    stall_tol: float = 0.1                   # stall speed iteration tolerance [m/s]
    stall_max_iter: int = 20                 # stall speed iteration limit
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
    polar_velocity: float = init.v_recon     # speed at which CLCD_polar is built [m/s]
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
        if not 0 < self.v_envelope_min < self.v_envelope_max:
            raise ValueError("need 0 < v_envelope_min < v_envelope_max")
        if self.re_per_decade < 1 or self.n_re_ref < 1:
            raise ValueError("re_per_decade and n_re_ref must be >= 1")
        if self.stall_tol <= 0 or self.stall_max_iter < 1:
            raise ValueError("stall_tol must be > 0 and stall_max_iter >= 1")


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
#       └──► wing_polars(db, Re grid) ───────────► sections_from_polars ──► TabulatedSections
#
# XFOIL only runs at points of the fixed Re lattice (re_lattice). AeroModel keeps
# ONE lattice grid per wing covering the whole flight envelope (see
# AeroModel.ensure_envelope); build_sections is the stand-alone variant for a
# single flight condition (lattice points bracketing that condition only).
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
                   re_per_decade: int = 8, re_floor: float = 3e4,
                   xfoil_settings: dict[str, XfoilSettings] | None = None):
    """Run (or fetch from cache) XFOIL at the lattice Re values that bracket the
    Re range this wing sees at this flight condition (re_lattice) and return
    (TabulatedSections, polars).
    xfoil_settings: {airfoil_key: XfoilSettings} (xfoil_settings_for); None = db default."""
    re_cp = condition.reynolds(geom.chord)
    re_values = re_lattice(re_cp.min(), re_cp.max(), per_decade=re_per_decade,
                           re_floor=re_floor)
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

        self._envelope: tuple[float, float] | None = None   # (v_lo, v_hi) covered [m/s]
        self._re_grid: np.ndarray | None = None              # XFOIL Re values
        self._envelope_polars: dict[str, PolarGrid] | None = None
        self._solvers: dict[float, tuple] = {}     # v -> (solver, sections, polars)
        self._sweeps: dict[float, tuple] = {}      # v -> (table, results)
        self._points: dict[tuple, object] = {}     # (v, CL) -> LLTResult
        self._stall: dict[float, dict] = {}        # m -> stall_point result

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

    # --- reference Reynolds number (labels of the wing polars) ----------------
    def re_ref(self, v) -> float:
        """Re_ref = v * c_MAC / nu, with c_MAC of the lifting-line geometry."""
        return float(v) * self.mac / init.nu

    def velocity_for_re_ref(self, re_ref) -> float:
        """Airspeed [m/s] at which the wing has this Re_ref."""
        return float(re_ref) * init.nu / self.mac

    # --- XFOIL Re grid over the flight envelope --------------------------------
    def _re_range(self, v_lo, v_hi) -> tuple[float, float]:
        """Lowest and highest control-point Re between the speeds v_lo and v_hi."""
        c = self.geom.chord
        return v_lo * float(c.min()) / init.nu, v_hi * float(c.max()) / init.nu

    def ensure_envelope(self, v_lo, v_hi=None) -> bool:
        """Make the XFOIL Re grid cover every control point from v_lo to v_hi
        (v_hi = v_lo if omitted). The first call also covers AeroSettings
        v_envelope_min..v_envelope_max. The grid only grows: new lattice points are
        added (XFOIL runs only on cache misses) and the per-speed results are
        cleared, so they are rebuilt on the grown grid. Returns True if it grew."""
        v_hi = v_lo if v_hi is None else v_hi
        if self._envelope is None:
            lo, hi = self.settings.v_envelope_min, self.settings.v_envelope_max
        else:
            lo, hi = self._envelope
        lo, hi = min(lo, float(v_lo)), max(hi, float(v_hi))
        if self._envelope_polars is not None and (lo, hi) == self._envelope:
            return False
        s = self.settings
        re_values = re_lattice(*self._re_range(lo, hi), per_decade=s.re_per_decade,
                               re_floor=s.re_floor)
        self._envelope = (lo, hi)
        if self._re_grid is not None and np.array_equal(re_values, self._re_grid):
            return False                     # lattice already covers it
        if s.verbose and self._re_grid is not None:
            print(f"[aero] Re grid extended to {lo:.2f}..{hi:.2f} m/s "
                  f"({re_values[0]:.3g}..{re_values[-1]:.3g}, {len(re_values)} values)")
        self._envelope_polars = wing_polars(self.wing, self._db, re_values, self.xfoil_settings)
        self._re_grid = re_values
        for cache in (self._solvers, self._sweeps, self._points, self._stall):
            cache.clear()
        return True

    @property
    def envelope_polars(self) -> dict[str, PolarGrid]:
        """{airfoil_key: PolarGrid} on the envelope Re grid (XFOIL on first use)."""
        if self._envelope_polars is None:
            self.ensure_envelope(self.settings.v_envelope_min, self.settings.v_envelope_max)
        return self._envelope_polars

    @property
    def envelope_speeds(self) -> tuple[float, float]:
        """(v_lo, v_hi) [m/s] the Re grid currently covers."""
        self.envelope_polars
        return self._envelope

    @property
    def re_grid(self) -> np.ndarray:
        """Reynolds numbers XFOIL was run at for this wing."""
        self.envelope_polars
        return self._re_grid

    # --- lifting-line solver per flight speed ----------------------------------
    def solver(self, v) -> LiftingLineSolver:
        return self._solver_entry(v)[0]

    def polars(self, v) -> dict[str, PolarGrid]:
        return self._solver_entry(v)[2]

    def _solver_entry(self, v):
        key = round(float(v), 6)
        if key not in self._solvers:
            self.ensure_envelope(v)            # may clear the per-speed caches
            cond = self.condition(v)
            polars = self.envelope_polars
            sections = sections_from_polars(self.geom, wing_stations(self.wing, cond.velocity,
                                                                     cond.nu),
                                            polars, cond, self.settings.re_floor)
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

    # --- stall at the wing's own Reynolds number --------------------------------
    def stall_point(self, m) -> dict:
        """Stall speed of the wing with mass m [kg], using the wing CL_max at
        that same speed (solve_stall_speed, from v_envelope_min). The Re grid
        grows if the stall speed falls below the envelope. Cached per mass.
        Returns dict:
          v_stall       sqrt(2 m g / (rho S CL_max))  [m/s]
          CL_max        wing CL_max at v_eval  [-]
          alpha_CL_max  wing angle of attack at CL_max  [deg]
          v_eval        speed of that sweep, |v_eval - v_stall| < stall_tol  [m/s]
          Re_ref        v_stall * c_MAC / nu  [-]
          iterations, converged, history [(v_eval, CL_max, v_stall), ...]"""
        key = round(float(m), 9)
        if key not in self._stall:
            s = self.settings
            res = solve_stall_speed(self.CL_max, m, self.S, v0=s.v_envelope_min,
                                    tol=s.stall_tol, max_iter=s.stall_max_iter)
            res["alpha_CL_max"] = self.alpha_CL_max(res["v_eval"])
            res["Re_ref"] = self.re_ref(res["v_stall"])
            self._stall[key] = res
        return self._stall[key]

    # --- wing polars labelled by Re_ref -------------------------------------------
    def default_re_refs(self, v_lo=None, v_hi=None) -> np.ndarray:
        """settings.n_re_ref log-spaced Re_ref labels (3 significant figures)
        between the speeds v_lo and v_hi (default: the current envelope)."""
        env_lo, env_hi = self.envelope_speeds
        v_lo = env_lo if v_lo is None else v_lo
        v_hi = env_hi if v_hi is None else v_hi
        n = self.settings.n_re_ref
        vals = [self.re_ref(v_lo)] if n == 1 else np.geomspace(self.re_ref(v_lo),
                                                               self.re_ref(v_hi), n)
        return np.unique([float(f"{r:.3g}") for r in vals])

    def wing_polar_family(self, re_refs=None) -> pd.DataFrame:
        """Wing polars (lifting-line alpha sweeps), one per Re_ref label.
        The speed of each is V = Re_ref * nu / c_MAC; every control point uses
        its own Re = V c / nu. Long format, columns:
          Re_ref, V, alpha_deg, CL, CDi, CDp, CD, Cm, L/D,
          valid    converged and every station inside the polar data
          attached on the pre-stall branch, low alpha up to CL_max
        re_refs: labels; None = default_re_refs()."""
        re_refs = self.default_re_refs() if re_refs is None else np.atleast_1d(re_refs)
        speeds = [self.velocity_for_re_ref(r) for r in re_refs]
        self.ensure_envelope(min(speeds), max(speeds))   # all polars on the same grid
        frames = []
        for r, v in zip(re_refs, speeds):
            table, _ = self.sweep(v)
            df = table[["alpha_deg", "CL", "CDi", "CDp", "CD", "Cm", "L/D", "valid"]].copy()
            df["attached"] = df.index.isin(self._attached_branch(v))
            df.insert(0, "V", v)
            df.insert(0, "Re_ref", float(r))
            frames.append(df)
        return pd.concat(frames, ignore_index=True)

    def polar_family_summary(self, re_refs=None) -> pd.DataFrame:
        """One row per Re_ref from the attached branch: V, CL_max, alpha_CL_max,
        CD_min, CL_at_CD_min, LD_max, CL_at_LD_max, alpha_LD_max."""
        fam = self.wing_polar_family(re_refs)
        rows = []
        for r, g in fam.groupby("Re_ref", sort=True):
            a = g[g["attached"]]
            i_max, i_cd = a["CL"].idxmax(), a["CD"].idxmin()
            pos = a[a["CL"] > 0]
            i_ld = pos["L/D"].idxmax() if len(pos) else None
            rows.append({
                "Re_ref": r, "V": g["V"].iloc[0],
                "CL_max": a.at[i_max, "CL"], "alpha_CL_max": a.at[i_max, "alpha_deg"],
                "CD_min": a.at[i_cd, "CD"], "CL_at_CD_min": a.at[i_cd, "CL"],
                "LD_max": np.nan if i_ld is None else a.at[i_ld, "L/D"],
                "CL_at_LD_max": np.nan if i_ld is None else a.at[i_ld, "CL"],
                "alpha_LD_max": np.nan if i_ld is None else a.at[i_ld, "alpha_deg"],
            })
        return pd.DataFrame(rows)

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
    """Build the model and run XFOIL, the sweep at polar_velocity and the stall
    iteration now, instead of on the first output call."""
    model = get_model(design_variables)
    stall_point(design_variables)
    model.sweep(settings().polar_velocity)
    return model


# ============================================================================
# PART A - OUTPUTS (other teams call these)
# ============================================================================
def wing_area(design_variables):
    """Wing reference area S.  Returns float [m^2].  Used by: Performance, Structures."""
    return get_model(design_variables).S


def CL_max(design_variables):
    """Highest lift coefficient of the wing at its own stall speed, i.e. at the
    Reynolds numbers of stall (see stall_point). stall_speed(m, S, CL_max(dv))
    therefore gives the consistent stall speed (within AeroSettings.stall_tol).
    Returns float [-].  Used by: Performance (stall speed, f_stall, take-off).
    NOTE: untrimmed wing value. The RFP recalculates v_stall trimmed (C_M = 0)
    with XFLR5; trim with the all-moving wing comes later."""
    return stall_point(design_variables)["CL_max"]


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
    model = get_model(design_variables)
    sp = stall_point(design_variables)
    v_s = sp["v_stall"]
    # CL_max was evaluated at v_eval (within stall_tol of v_s); cap at the CL_max
    # of the sweep at v_s itself, so the point stays on the attached branch.
    return model.lift_distribution(v_s, min(sp["CL_max"], model.CL_max(v_s)))


def lift_dist_max_speed(design_variables):
    """Lift along the half span at max_velocity (lift = weight). Same format as above.
    Used by: Structures (bending + torsion at 25 m/s)."""
    return lift_distribution(design_variables, design_variables["max_velocity"])


def NP_position(design_variables):
    """Neutral point x_NP from the wing root leading edge [m], + = towards tail.
    Returns float [m].  Used by: static_margin, stability check.
    Status: WING ONLY. There are no tail (projected V-tail) design variables
    and no fuselage moment term yet, so x_NP = wing aerodynamic centre and
    static_margin is not meaningful until they are added."""
    model = get_model(design_variables)
    return neutral_point(
        CL_alpha_W=wing_lift_curve_slope(model, settings().polar_velocity),
        x_AC_W=wing_ac_position(model),
        CM_alpha_fus=0.0,            # TODO: fuselage (Munk) moment term
        CL_alpha_HT_isolated=0.0,    # TODO: tail, no tail design variables yet
        x_AC_HT=0.0,
        q_HT_over_q=0.9,
        dalpha_HT_dalpha=1.0,
        S_HT=0.0,
        S=model.S,
        c_mac=model.mac,
    )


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


def solve_stall_speed(cl_max_at, m, S, v0, tol=0.1, max_iter=20, rho=init.rho) -> dict:
    """Stall speed with CL_max taken at the stall speed itself (CL_max rises
    with Reynolds number). Fixed-point iteration from v0:
        v_{k+1} = stall_speed(m, S, cl_max_at(v_k))   until |v_{k+1} - v_k| < tol.
    It contracts fast: CL_max changes only weakly with v.
    cl_max_at(v): wing CL_max at airspeed v [m/s].
    Returns dict v_stall (= v_{k+1}), CL_max (= cl_max_at(v_eval)), v_eval (= v_k),
    iterations, converged, history [(v_k, CL_max, v_{k+1}), ...]."""
    v, history = float(v0), []
    for it in range(1, max_iter + 1):
        cl = float(cl_max_at(v))
        v_new = stall_speed(m, S, cl, rho)
        history.append((v, cl, v_new))
        if abs(v_new - v) < tol:
            break
        v = v_new
    converged = abs(v_new - v) < tol
    if not converged:
        warnings.warn(f"stall speed iteration not converged after {max_iter} steps: "
                      f"last change {abs(v_new - v):.3f} m/s")
    return {"v_stall": v_new, "CL_max": cl, "v_eval": v, "iterations": it,
            "converged": converged, "history": history}


def stall_point(design_variables) -> dict:
    """Self-consistent stall point of the aircraft (mass from Structures):
    v_stall, CL_max at that speed, alpha_CL_max, Re_ref, ... (AeroModel.stall_point)."""
    m = structures.aircraft_mass(design_variables)
    return get_model(design_variables).stall_point(m)


# --- step 4: wing polars by reference Reynolds number -------------------------
def wing_polar_family(design_variables, re_refs=None) -> pd.DataFrame:
    """Wing polars labelled by Re_ref = V c_MAC / nu (AeroModel.wing_polar_family).
    re_refs None: settings().n_re_ref labels from the stall speed to v_envelope_max."""
    model = get_model(design_variables)
    if re_refs is None:
        re_refs = model.default_re_refs(stall_point(design_variables)["v_stall"],
                                        settings().v_envelope_max)
    return model.wing_polar_family(re_refs)


def polar_family_summary(design_variables, re_refs=None) -> pd.DataFrame:
    """One row per Re_ref: V, CL_max, CD_min, (L/D)_max, ... (same labels as
    wing_polar_family)."""
    model = get_model(design_variables)
    if re_refs is None:
        re_refs = model.default_re_refs(stall_point(design_variables)["v_stall"],
                                        settings().v_envelope_max)
    return model.polar_family_summary(re_refs)


# --- step 6: stability (neutral point) ------------------------------------------
def wing_ac_position(model: AeroModel) -> float:
    """Wing aerodynamic centre x_AC_W [m] from the wing root leading edge,
    + = towards tail: the quarter chord of the MAC. Wing.create_table places
    every section at x_LE = spar * (c_root - c), so the local quarter chord is
    at spar * (c_root - c) + c / 4 (a straight line for spar = 25 %)."""
    w = model.wing
    return w.spar_position * (w.root_chord - model.mac) + 0.25 * model.mac


def wing_lift_curve_slope(model: AeroModel, v, cl_fraction=0.7) -> float:
    """Wing lift-curve slope CL_alpha_W [1/rad]: least-squares slope of the
    lifting-line sweep at speed v, on the attached branch up to
    cl_fraction * CL_max (linear range)."""
    table, _ = model.sweep(v)
    t = table.loc[model._attached_branch(v)]
    t = t[t["CL"] <= cl_fraction * t["CL"].max()]
    if len(t) < 2:
        raise RuntimeError(f"Too few linear-range sweep points for CL_alpha at v = {v} m/s")
    slope_per_deg = np.polyfit(t["alpha_deg"].to_numpy(float), t["CL"].to_numpy(float), 1)[0]
    return float(np.degrees(slope_per_deg))


def neutral_point(CL_alpha_W, x_AC_W, CM_alpha_fus, CL_alpha_HT_isolated, x_AC_HT,
                  q_HT_over_q, dalpha_HT_dalpha, S_HT, S, c_mac):
    """Neutral point x_NP [m] from the wing root leading edge, + = towards tail.

        CL_alpha_HT = q_HT/q * (1 - deps/dalpha) * S_HT/S * CL_alpha_HT_isolated
        x_NP = (CL_alpha_W x_AC_W - CM_alpha_fus c_mac + CL_alpha_HT x_AC_HT)
               / (CL_alpha_W + CL_alpha_HT)

    (moment balance about the root leading edge; NP = where dCM/dalpha = 0).
    CL_alpha_W           wing lift-curve slope                       [1/rad]
    x_AC_W, x_AC_HT      wing / tail aerodynamic centre              [m]
    CM_alpha_fus         fuselage moment derivative, nose-up +,
                         referenced to S and c_mac (> 0 destabilizing) [1/rad]
    CL_alpha_HT_isolated lift-curve slope of the tail on its own area [1/rad]
    q_HT_over_q          tail dynamic pressure ratio eta_H           [-]
    dalpha_HT_dalpha     1 - downwash gradient deps/dalpha           [-]
    S_HT                 horizontal tail area; for the V-tail the
                         projected horizontal area                   [m^2]
    S, c_mac             wing reference area [m^2], wing MAC [m]
    S_HT = 0 gives the wing(-fuselage) neutral point."""
    CL_alpha_HT = q_HT_over_q * dalpha_HT_dalpha * (S_HT / S) * CL_alpha_HT_isolated
    return ((CL_alpha_W * x_AC_W - CM_alpha_fus * c_mac + CL_alpha_HT * x_AC_HT)
            / (CL_alpha_W + CL_alpha_HT))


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


def report_stall_and_family(design_variables, re_refs=None):
    """Print the stall iteration and the wing polars by Re_ref."""
    model = get_model(design_variables)
    m = structures.aircraft_mass(design_variables)
    sp = stall_point(design_variables)
    _header(f"6. Stall speed from the wing's own CL_max (m = {m:.3f} kg, S = {model.S:.4f} m^2)")
    for k, (v, cl, v_new) in enumerate(sp["history"], 1):
        print(f"  iteration {k}: CL_max({v:.3f} m/s, Re_ref {model.re_ref(v):.3g}) = {cl:.4f}"
              f"  ->  v_stall = {v_new:.3f} m/s")
    state = "converged" if sp["converged"] else "NOT converged"
    print(f"v_stall = {sp['v_stall']:.2f} m/s, CL_max = {sp['CL_max']:.4f} at alpha = "
          f"{sp['alpha_CL_max']:.1f} deg, Re_ref = {sp['Re_ref']:.3g} ({state}, "
          f"tol {settings().stall_tol} m/s)")
    lo, hi = model.envelope_speeds
    print(f"XFOIL Re grid: {lo:.2f}..{hi:.2f} m/s -> {len(model.re_grid)} Re values "
          f"{model.re_grid.min():.3g}..{model.re_grid.max():.3g}, polar database {model._db.stats}")

    _header(f"7. Wing polars by Re_ref = V c_MAC / nu (c_MAC = {model.mac:.4f} m)")
    print(polar_family_summary(design_variables, re_refs).round(4).to_string(index=False))
    return sp


def plot_polar_family(design_variables, re_refs=None, show=True):
    """Wing CL-alpha and drag polar (attached branch) for each Re_ref label."""
    import matplotlib.pyplot as plt

    fam = wing_polar_family(design_variables, re_refs)
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    model = get_model(design_variables)
    fig.suptitle(f"Wing polars by Re_ref (NACA {model.wing.NACA}, c_MAC = {model.mac:.3f} m)")
    for r, g in fam.groupby("Re_ref", sort=True):
        a = g[g["attached"]]
        lbl = f"Re_ref {r:.3g} (V {g['V'].iloc[0]:.1f} m/s)"
        line, = ax[0].plot(a["alpha_deg"], a["CL"], "-o", ms=2, label=lbl)
        ax[1].plot(a["CD"], a["CL"], "-", color=line.get_color(), label=lbl)
    ax[0].set(title="CL vs alpha (up to CL_max)", xlabel="alpha [deg]", ylabel="CL")
    ax[1].set(title="Wing drag polar (CDi + CDp)", xlabel="CD", ylabel="CL")
    for a in ax:
        a.grid(True, alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    if show:
        plt.show()
    return fig


def plot(model: AeroModel, v=None, alpha_spanwise=5.0, show=True):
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
    if show:
        plt.show()
    return fig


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
    report_stall_and_family(BASELINE_DESIGN)
    if not args.no_plot:
        plot_polar_family(BASELINE_DESIGN, show=False)
        plot(model)
    return model




if __name__ == "__main__":
    # Run through the package module, so AeroSettings in baseline_design.py and
    # here are the same class (python -m loads this file a second time as __main__).
    from aerodynamics import aerodynamics as _aero

    _aero.main()
