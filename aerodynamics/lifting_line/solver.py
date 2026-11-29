"""
Numerical nonlinear lifting-line solver (discrete Prandtl lifting line with
tabulated section data).

Unknowns: Gamma_j, the horseshoe strength of each of the N panels.

  1. Downwash at control point i (trailing legs at the panel edges y_a, y_b):
         w_i = sum_j D_ij Gamma_j,
         D_ij = 1/(4 pi) * [ 1/(y_i - y_a,j) - 1/(y_i - y_b,j) ]
  2. Induced and effective angle:
         alpha_i   = atan(w_i / V)
         alpha_eff = alpha + twist - alpha_i
  3. Kutta-Joukowski must agree with the section polar:
         R_i(Gamma) = Gamma_i - 0.5 V c_i cl_i(alpha_eff,i) = 0

R(Gamma) = 0 is solved with Newton-Raphson (analytic Jacobian, backtracking
line search). If Newton stalls (e.g. negative lift slope beyond stall makes
the Jacobian near-singular) the solver switches to a damped quasi-Newton
iteration whose Jacobian uses max(dcl/dalpha, min_slope).

Beyond cl_max the steady lifting-line equations can have several solutions;
a converged result there is *a* solution, not necessarily the physical one.

Integrated coefficients (S = sum c dy, both wing halves):
    CL  = 2/(V S) sum Gamma dy
    CDi = 2/(V^2 S) sum Gamma w dy
    CDp = 1/S sum c cd dy
    Cm  = 1/(S mac) sum c^2 cm dy        (about the quarter-chord line)
    e   = CL^2 / (pi AR CDi)
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .geometry import FlightCondition, LLTGeometry
from .sections import SectionCoefficients, SectionModel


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
            msgs.append(f"{n_out}/{g.n} control points outside the polar data "
                        f"(cl held at the last converged value; likely stalled)")
        return LLTResult(alpha_deg, cond, g, G, w, np.degrees(a_i),
                         np.degrees(alpha_geo - a_i), sc, float(CL), float(CDi), float(CDp),
                         float(Cm), float(e), converged, it, err, method, msgs)
