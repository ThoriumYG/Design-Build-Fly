"""
Nonlinear lifting-line solver. Knows nothing about XFOIL: it only needs an
LLTGeometry, a FlightCondition and a section model (TabulatedSections from
XFOIL data, or LinearSections for verification).

Sections of this file:
  geometry  - FlightCondition, LLTGeometry (panel layout)
  sections  - SectionCoefficients, TabulatedSections, LinearSections
  solver    - LiftingLineSolver, LLTResult, downwash_matrix
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Optional, Protocol

import numpy as np
import pandas as pd

__all__ = ["FlightCondition", "LLTGeometry", "LinearSections", "SectionCoefficients",
           "SectionModel", "TabulatedSections", "LiftingLineSolver", "LLTResult",
           "downwash_matrix"]


# ============================================================================
# geometry
# ============================================================================
# The LLTGeometry class defines the lifting-line discretisation points.
#
# The FlightCondition class stores the parameters for the given flight condition.
#
# Model: straight, unswept lifting line along y (the quarter-chord line), wing
# in the x-y plane, freestream along +x. The span is split into N panels, each
# carrying one horseshoe vortex of constant strength Gamma_j with trailing legs
# at the panel edges. The control point of each panel is where the section
# lift is evaluated.
#
# !!! Note. At the moment the pipeline does NOT support dihedral angles. This needs to be
# added so that we can calculate also the coefficients for the vtail !!!
#
# Input convention (`LLTGeometry.from_stations`):
#   y          station positions [m]. If all y >= 0 the table is taken as a
#              half wing (root at y=0, tip at y=b/2) and mirrored; if it
#              contains negative y it is used as the full span.
#   chord      local chord [m] (may be 0 at the tip)
#   twist_deg  local geometric twist [deg], positive nose-up, added to the
#              wing angle of attack

@dataclass(frozen=True)
class FlightCondition:
    """Shared by both steps: XFOIL needs V and nu (-> Re), the solver needs V and rho."""
    velocity: float                 # freestream speed [m/s]
    nu: float                       # kinematic viscosity [m^2/s]
    rho: float = 1.225              # density [kg/m^3], only for dimensional loads

    def reynolds(self, chord):
        return self.velocity * np.asarray(chord, float) / self.nu

    @property
    def q(self) -> float:
        return 0.5 * self.rho * self.velocity ** 2


@dataclass(frozen=True)
class LLTGeometry:
    y_edges: np.ndarray             # (N+1,) panel edges = trailing-vortex positions [m]
    y_cp: np.ndarray                # (N,)   control points [m]
    chord: np.ndarray               # (N,)   chord at control points [m]
    twist_deg: np.ndarray           # (N,)   twist at control points [deg]
    spacing: str = "cosine"
    dy: np.ndarray = field(init=False)
    span: float = field(init=False)
    area: float = field(init=False)
    aspect_ratio: float = field(init=False)
    mac: float = field(init=False)  # mean aerodynamic chord, integral c^2 dy / S

    def __post_init__(self):
        dy = np.diff(self.y_edges)
        area = float(np.sum(self.chord * dy))
        span = float(self.y_edges[-1] - self.y_edges[0])
        object.__setattr__(self, "dy", dy)
        object.__setattr__(self, "span", span)
        object.__setattr__(self, "area", area)
        object.__setattr__(self, "aspect_ratio", span ** 2 / area)
        object.__setattr__(self, "mac", float(np.sum(self.chord ** 2 * dy) / area))

    @property
    def n(self) -> int:
        return len(self.y_cp)

    @classmethod
    def from_stations(cls, y, chord, twist_deg, n_panels: int = 40,
                      spacing: str = "cosine") -> "LLTGeometry":
        y, chord, twist = (np.asarray(a, float) for a in (y, chord, twist_deg))
        order = np.argsort(y)
        y, chord, twist = y[order], chord[order], twist[order]
        half = y.min() >= -1e-12
        y_lo, y_hi = (-y.max(), y.max()) if half else (y.min(), y.max())

        if spacing == "cosine":       # panels cluster at the tips, where Gamma varies fastest
            th = np.linspace(0.0, np.pi, n_panels + 1)
            th_cp = 0.5 * (th[:-1] + th[1:])
            s_edges, s_cp = 0.5 * (1 - np.cos(th)), 0.5 * (1 - np.cos(th_cp))
        elif spacing == "uniform":
            s_edges = np.linspace(0.0, 1.0, n_panels + 1)
            s_cp = 0.5 * (s_edges[:-1] + s_edges[1:])
        else:
            raise ValueError("spacing must be 'cosine' or 'uniform'")
        y_edges = y_lo + (y_hi - y_lo) * s_edges
        y_cp = y_lo + (y_hi - y_lo) * s_cp

        yq = np.abs(y_cp) if half else y_cp
        return cls(y_edges=y_edges, y_cp=y_cp,
                   chord=np.interp(yq, y, chord), twist_deg=np.interp(yq, y, twist),
                   spacing=spacing)


# ============================================================================
# sections
# ============================================================================
# THE INTERFACE between the 2D data (XFOIL) and the lifting-line solver.
#
# The solver calls
#
#     coeffs = sections.evaluate(alpha_eff_rad)      # array, one value per control point
#
# and needs back a `SectionCoefficients` with cl, cd, cm, dcl/dalpha [1/rad]
# and an `in_range` flag per control point.
#
# Two implementations:
#   * TabulatedSections - one polar table row per control point, filled from
#                         XFOIL by `aerodynamics.sections_from_polars` (plain
#                         numpy, no XFOIL import here)
#   * LinearSections    - cl = a (alpha - alpha_L0); for verification against
#                         classical results and for quick studies

@dataclass
class SectionCoefficients:
    cl: np.ndarray              # (N,)
    cd: np.ndarray              # (N,) profile drag
    cm: np.ndarray              # (N,) about the quarter chord
    dcl_dalpha: np.ndarray      # (N,) [1/rad], used for the Newton Jacobian
    in_range: np.ndarray        # (N,) bool, False -> alpha outside the polar data
    above_range: Optional[np.ndarray] = None  # (N,) bool, True -> above the data (stall side)


class SectionModel(Protocol):
    n: int                                    # number of control points
    condition: Optional[FlightCondition]      # condition the data was made for (None = Re-independent)

    def evaluate(self, alpha_eff_rad: np.ndarray) -> SectionCoefficients: ...


class TabulatedSections:
    """Per-control-point polars on one uniform alpha grid.

    alpha_deg : (M,) uniform grid [deg]
    cl, cd, cm: (N, M), NaN where no data. For each row the contiguous run of
                valid points around alpha = 0 is used; outside it alpha is
                clamped to the run's end (cl held constant, slope 0) and
                `in_range` is False. No post-stall model is applied: results
                with out-of-range stations should be treated as unreliable.
    """

    def __init__(self, alpha_deg, cl, cd, cm, condition: FlightCondition | None = None,
                 re=None, labels=None):
        # --- Alpha grid -------------------------------------------------------
        # evaluate() finds the table index with a single division by the step,
        # so the grid must be uniform.
        self.alpha = np.asarray(alpha_deg, float)
        steps = np.diff(self.alpha)
        is_uniform = np.allclose(steps, steps[0], rtol=1e-6, atol=1e-9)
        if len(self.alpha) < 3 or not is_uniform:
            raise ValueError("alpha_deg must be a uniform grid with >= 3 points")
        self.da = float(steps[0])              # grid step [deg]

        # --- Coefficient tables ----------------------------------------------
        # Copy into float arrays (np.array copies), since the padding below
        # writes into them and must not modify the caller's data.
        tables = [np.array(np.atleast_2d(t), float) for t in (cl, cd, cm)]
        n_alpha = len(self.alpha)
        if any(t.shape != tables[0].shape or t.shape[1] != n_alpha for t in tables):
            raise ValueError("cl, cd, cm must all be (N, len(alpha_deg))")

        self.n = tables[0].shape[0]            # number of control points
        self.condition = condition
        self.re = None if re is None else np.asarray(re, float)
        self.labels = labels

        # --- Usable alpha range per control point ----------------------------
        # A point is usable only if cl, cd and cm all exist there. For each row
        # keep the contiguous usable run closest to alpha = 0; XFOIL often
        # leaves gaps near stall and we don't want to bridge across them.
        valid = np.isfinite(tables[0]) & np.isfinite(tables[1]) & np.isfinite(tables[2])
        i_zero = int(np.argmin(np.abs(self.alpha)))   # grid index nearest alpha = 0

        self.i_lo = np.empty(self.n, int)      # first index of the usable run (inclusive)
        self.i_hi = np.empty(self.n, int)      # last index of the usable run (inclusive)
        bad_rows = []
        for row in range(self.n):
            lo, hi = _valid_run(valid[row], i_zero)
            if hi - lo < 2:                    # need at least 3 points
                bad_rows.append(row)
                continue
            self.i_lo[row], self.i_hi[row] = lo, hi

            # Overwrite everything outside the run with the run's end values,
            # so no NaNs remain and interpolation near the edges stays finite.
            for t in tables:
                t[row, :lo] = t[row, lo]
                t[row, hi + 1:] = t[row, hi]

        if bad_rows:
            raise ValueError(
                f"No usable polar data around alpha=0 at control points {bad_rows}")

        self.cl, self.cd, self.cm = tables
        # Limits of the usable range in degrees, used for clamping in evaluate()
        self.alpha_lo = self.alpha[self.i_lo]
        self.alpha_hi = self.alpha[self.i_hi]

    def evaluate(self, alpha_eff_rad) -> SectionCoefficients:
        """Linearly interpolate each control point's polar at its own alpha.

        alpha_eff_rad : (N,) effective angle of attack per control point [rad]
        """
        alpha = np.degrees(np.asarray(alpha_eff_rad, float))   # tables are in degrees

        # --- Clamp to each row's usable range ---------------------------------
        # Flag stations outside their polar data (small tolerance so a value
        # sitting exactly on the edge still counts as in range), then clamp so
        # the table lookup below never leaves the usable run.
        tol = 1e-9
        in_range = (alpha >= self.alpha_lo - tol) & (alpha <= self.alpha_hi + tol)
        alpha_clamped = np.clip(alpha, self.alpha_lo, self.alpha_hi)

        # --- Locate alpha in the grid -----------------------------------------
        # On a uniform grid, alpha[i] = alpha[0] + i * da, so the fractional
        # index is a single division (this is why the grid must be uniform).
        pos = (alpha_clamped - self.alpha[0]) / self.da

        # Index of the grid point just below alpha. Capping at i_hi - 1 keeps
        # k + 1 inside the run; at the upper edge this gives k = i_hi - 1 with
        # frac = 1, i.e. exactly the last point.
        k = np.clip(np.floor(pos).astype(int), self.i_lo, self.i_hi - 1)
        frac = pos - k                         # 0 at alpha[k], 1 at alpha[k + 1]

        # Each control point reads its own row of the tables.
        rows = np.arange(self.n)

        def interp(table):
            lower = table[rows, k]
            upper = table[rows, k + 1]
            return lower + frac * (upper - lower)

        # --- Lift-curve slope for the Newton Jacobian -------------------------
        # Slope of the segment alpha lies on, per radian. Outside the data cl is
        # held constant by the clamping, so its true slope there is zero.
        dcl_dalpha = (self.cl[rows, k + 1] - self.cl[rows, k]) / np.radians(self.da)
        dcl_dalpha = np.where(in_range, dcl_dalpha, 0.0)

        return SectionCoefficients(
            cl=interp(self.cl),
            cd=interp(self.cd),
            cm=interp(self.cm),
            dcl_dalpha=dcl_dalpha,
            in_range=in_range,
            above_range=alpha > self.alpha_hi + tol,
        )


class LinearSections:
    """cl = cl_alpha (alpha - alpha_L0), constant cd0 and cm0. Re-independent."""

    def __init__(self, n: int, cl_alpha=2 * np.pi, alpha_L0_deg=0.0, cd0=0.0, cm0=0.0):
        self.n = n
        self.condition = None
        b = lambda v: np.broadcast_to(np.asarray(v, float), (n,)).copy()
        self.cl_alpha, self.alpha_L0 = b(cl_alpha), np.radians(b(alpha_L0_deg))
        self.cd0, self.cm0 = b(cd0), b(cm0)

    def evaluate(self, alpha_eff_rad) -> SectionCoefficients:
        a = np.asarray(alpha_eff_rad, float)
        return SectionCoefficients(self.cl_alpha * (a - self.alpha_L0), self.cd0.copy(),
                                   self.cm0.copy(), self.cl_alpha.copy(),
                                   np.ones(self.n, bool), np.zeros(self.n, bool))


def _valid_run(ok_row, i0):
    """(lo, hi) inclusive indices of the contiguous True run nearest to i0."""
    idx = np.flatnonzero(ok_row)
    if len(idx) == 0:
        return 0, -1
    start = idx[np.argmin(np.abs(idx - i0))]
    lo = hi = start
    while lo > 0 and ok_row[lo - 1]:
        lo -= 1
    while hi < len(ok_row) - 1 and ok_row[hi + 1]:
        hi += 1
    return lo, hi


# ============================================================================
# solver
# ============================================================================
# Numerical nonlinear lifting-line solver (discrete Prandtl lifting line with
# tabulated section data).
#
# Unknowns: Gamma_j, the horseshoe strength of each of the N panels.
#
#   1. Downwash at control point i (trailing legs at the panel edges y_a, y_b):
#          w_i = sum_j D_ij Gamma_j,
#          D_ij = 1/(4 pi) * [ 1/(y_i - y_a,j) - 1/(y_i - y_b,j) ]
#   2. Induced and effective angle:
#          alpha_i   = atan(w_i / V)
#          alpha_eff = alpha + twist - alpha_i
#   3. Kutta-Joukowski must agree with the section polar:
#          R_i(Gamma) = Gamma_i - 0.5 V c_i cl_i(alpha_eff,i) = 0
#
# R(Gamma) = 0 is solved with Newton-Raphson (analytic Jacobian, backtracking
# line search). If Newton stalls (e.g. negative lift slope beyond stall makes
# the Jacobian near-singular) the solver switches to a damped quasi-Newton
# iteration whose Jacobian uses max(dcl/dalpha, min_slope).
#
# Beyond cl_max the steady lifting-line equations can have several solutions;
# a converged result there is *a* solution, not necessarily the physical one.
#
# Integrated coefficients (S = sum c dy, both wing halves):
#     CL  = 2/(V S) sum Gamma dy
#     CDi = 2/(V^2 S) sum Gamma w dy
#     CDp = 1/S sum c cd dy
#     Cm  = 1/(S mac) sum c^2 cm dy        (about the quarter-chord line)
#     e   = CL^2 / (pi AR CDi)

def downwash_matrix(geom: LLTGeometry) -> np.ndarray:
    """D (N x N): w = D @ Gamma, w positive downward [m/s per m^2/s]."""
    yi = geom.y_cp[:, None]
    ya, yb = geom.y_edges[None, :-1], geom.y_edges[None, 1:]
    return (1.0 / (4 * np.pi)) * (1.0 / (yi - ya) - 1.0 / (yi - yb))


@dataclass
class LLTResult:
    alpha_deg: float
    condition: FlightCondition
    geometry: LLTGeometry
    gamma: np.ndarray               # (N,) circulation [m^2/s]
    w: np.ndarray                   # (N,) downwash [m/s]
    alpha_i_deg: np.ndarray         # (N,) induced angle
    alpha_eff_deg: np.ndarray       # (N,) effective section angle
    sections: SectionCoefficients   # cl, cd, cm, slope, in_range at the solution
    CL: float
    CDi: float
    CDp: float
    Cm: float
    e: float
    converged: bool
    iterations: int
    residual: float                 # max |R| / (V * mac)
    method: str                     # "newton", "newton+fallback" or "fallback"
    warnings: list[str] = field(default_factory=list)

    @property
    def CD(self) -> float:
        return self.CDi + self.CDp

    @property
    def lift(self) -> float:
        return self.CL * self.condition.q * self.geometry.area

    @property
    def n_out_of_range(self) -> int:
        return int((~self.sections.in_range).sum())

    def spanwise(self) -> pd.DataFrame:
        g, c = self.geometry, self.condition
        return pd.DataFrame({
            "y": g.y_cp, "chord": g.chord, "twist_deg": g.twist_deg, "gamma": self.gamma,
            "alpha_i_deg": self.alpha_i_deg, "alpha_eff_deg": self.alpha_eff_deg,
            "cl": self.sections.cl, "cd": self.sections.cd, "cm": self.sections.cm,
            "cl_c_over_cref": self.sections.cl * g.chord / g.mac,
            "lift_per_span": c.rho * c.velocity * self.gamma,
            "in_range": self.sections.in_range})

    def summary(self) -> dict:
        return {"alpha_deg": self.alpha_deg, "CL": self.CL, "CDi": self.CDi, "CDp": self.CDp,
                "CD": self.CD, "Cm": self.Cm, "e": self.e, "converged": self.converged,
                "iterations": self.iterations, "residual": self.residual,
                "method": self.method, "n_out_of_range": self.n_out_of_range}


class LiftingLineSolver:
    def __init__(self, geometry: LLTGeometry, sections: SectionModel, tol: float = 1e-10,
                 max_newton: int = 50, max_fallback: int = 500, relaxation: float = 0.5,
                 min_slope: float = 0.5):
        """tol: on max|R| / (V mac), i.e. on the local cl mismatch / 2.
        max_newton: Newton iterations before switching to the fallback.
        max_fallback, relaxation: fallback iterations and starting step factor.
        min_slope: lift-slope floor [1/rad] used by the fallback Jacobian."""
        if sections.n != geometry.n:
            raise ValueError(f"sections.n={sections.n} but geometry has {geometry.n} panels")
        self.geom, self.sections = geometry, sections
        self.tol, self.max_newton = tol, max_newton
        self.max_fallback, self.relaxation, self.min_slope = max_fallback, relaxation, min_slope
        self.D = downwash_matrix(geometry)

    # ------------------------------------------------------------------ public
    def solve(self, alpha_deg: float, condition: FlightCondition | None = None,
              gamma0: np.ndarray | None = None) -> LLTResult:
        cond = self._check_condition(condition)
        V, c = cond.velocity, self.geom.chord
        alpha_geo = np.radians(alpha_deg + self.geom.twist_deg)
        scale = V * self.geom.mac

        def state(G):
            w = self.D @ G
            a_i = np.arctan(w / V)
            sc = self.sections.evaluate(alpha_geo - a_i)
            return G - 0.5 * V * c * sc.cl, w, a_i, sc

        G = self._initial_guess(alpha_geo, V) if gamma0 is None else np.array(gamma0, float)
        R, w, a_i, sc = state(G)
        err = np.max(np.abs(R)) / scale
        it, method = 0, "newton"

        # ---- Newton-Raphson with backtracking
        while err > self.tol and it < self.max_newton:
            it += 1
            # dR_i/dGamma_j = delta_ij + 0.5 V c_i cl'_i * V/(V^2+w_i^2) * D_ij
            J = np.eye(self.geom.n) + (0.5 * V * c * sc.dcl_dalpha * V / (V**2 + w**2))[:, None] * self.D
            try:
                dG = np.linalg.solve(J, -R)
            except np.linalg.LinAlgError:
                break
            t, accepted = 1.0, False
            while t >= 1 / 64:
                trial = state(G + t * dG)
                e_new = np.max(np.abs(trial[0])) / scale
                if e_new < (1 - 1e-4 * t) * err or e_new <= self.tol:
                    G = G + t * dG
                    R, w, a_i, sc = trial
                    err, accepted = e_new, True
                    break
                t *= 0.5
            if not accepted:
                break

        # ---- fallback: damped quasi-Newton with the lift slope floored at a
        # positive value (keeps the matrix well conditioned past cl_max)
        if err > self.tol:
            method = "newton+fallback" if it else "fallback"
            omega = self.relaxation
            for _ in range(self.max_fallback):
                it += 1
                a_pos = np.maximum(sc.dcl_dalpha, self.min_slope)
                Jp = np.eye(self.geom.n) + (0.5 * V * c * a_pos * V / (V**2 + w**2))[:, None] * self.D
                dG = np.linalg.solve(Jp, -R)
                trial = state(G + omega * dG)
                e_new = np.max(np.abs(trial[0])) / scale
                if e_new < err or omega <= 1 / 256:
                    G = G + omega * dG
                    R, w, a_i, sc = trial
                    err = e_new
                    omega = min(1.0, 2 * omega)
                else:
                    omega *= 0.5
                if err <= self.tol or not np.isfinite(err):
                    break

        return self._result(alpha_deg, cond, G, w, a_i, alpha_geo, sc,
                            converged=bool(err <= self.tol), it=it, err=float(err), method=method)

    def sweep(self, alphas_deg, condition: FlightCondition | None = None
              ) -> tuple[pd.DataFrame, list[LLTResult]]:
        """Solve for each alpha, warm-starting from the previous solution.
        Order alphas outward from low lift (e.g. ascending from 0) so the warm
        start tracks the attached-flow branch into stall."""
        results, G = [], None
        for a in alphas_deg:
            res = self.solve(float(a), condition, gamma0=G)
            G = res.gamma if res.converged else None
            results.append(res)
        return pd.DataFrame([r.summary() for r in results]), results

    # ----------------------------------------------------------------- private
    def _check_condition(self, condition):
        sc = self.sections.condition
        if condition is None:
            if sc is None:
                raise ValueError("Pass a FlightCondition (the sections carry none).")
            return sc
        if sc is not None and (not np.isclose(sc.velocity, condition.velocity, rtol=1e-6)
                               or not np.isclose(sc.nu, condition.nu, rtol=1e-6)):
            warnings.warn("FlightCondition differs from the one the section polars were "
                          "built for: Re along the span is inconsistent. Rebuild the sections.")
        return condition

    def _initial_guess(self, alpha_geo, V):
        """Linearised LLT around alpha_geo: (I + diag(0.5 c a) D) Gamma = 0.5 V c cl(alpha_geo)."""
        sc = self.sections.evaluate(alpha_geo)
        a = np.where(sc.dcl_dalpha > 1.0, sc.dcl_dalpha, 2 * np.pi)
        c = self.geom.chord
        A = np.eye(self.geom.n) + (0.5 * c * a)[:, None] * self.D
        return np.linalg.solve(A, 0.5 * V * c * sc.cl)

    def _result(self, alpha_deg, cond, G, w, a_i, alpha_geo, sc, converged, it, err, method):
        g, V = self.geom, cond.velocity

        ## Integrands evaluated at panel control points, multiplied by
        ## the panel width dy and summed to get the integrated finite-wing coefficients.
        CL = 2 * np.sum(G * g.dy) / (V * g.area)
        CDi = 2 * np.sum(G * w * g.dy) / (V**2 * g.area)
        CDp = np.sum(g.chord * sc.cd * g.dy) / g.area
        Cm = np.sum(g.chord**2 * sc.cm * g.dy) / (g.area * g.mac)
        e = CL**2 / (np.pi * g.aspect_ratio * CDi) if CDi > 1e-14 else np.nan
        msgs = []
        if not converged:
            msgs.append(f"not converged: residual {err:.2e} after {it} iterations")
        n_out = int((~sc.in_range).sum())
        if n_out:
            n_above = n_out if sc.above_range is None else int(sc.above_range.sum())
            n_below = n_out - n_above
            if n_above:
                msgs.append(f"{n_above}/{g.n} control points above the polar data "
                            f"(cl held at the last converged value; likely stalled)")
            if n_below:
                msgs.append(f"{n_below}/{g.n} control points below the polar data "
                            f"(missing low-alpha XFOIL data; cl held at the lowest value)")
        return LLTResult(alpha_deg, cond, g, G, w, np.degrees(a_i),
                         np.degrees(alpha_geo - a_i), sc, float(CL), float(CDi), float(CDp),
                         float(Cm), float(e), converged, it, err, method, msgs)
