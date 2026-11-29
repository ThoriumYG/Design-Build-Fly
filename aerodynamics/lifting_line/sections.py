"""
THE INTERFACE between the 2D data (XFOIL) and the lifting-line solver.

The solver calls

    coeffs = sections.evaluate(alpha_eff_rad)      # array, one value per control point

and needs back a `SectionCoefficients` with cl, cd, cm, dcl/dalpha [1/rad]
and an `in_range` flag per control point.

Two implementations:
  * TabulatedSections - one polar table row per control point, filled from
                        XFOIL by `xfoil_to_llt.build_sections` (plain numpy,
                        no XFOIL import here)
  * LinearSections    - cl = a (alpha - alpha_L0); for verification against
                        classical results and for quick studies
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Protocol

import numpy as np

from .geometry import FlightCondition


@dataclass
class SectionCoefficients:
    cl: np.ndarray              # (N,)
    cd: np.ndarray              # (N,) profile drag
    cm: np.ndarray              # (N,) about the quarter chord
    dcl_dalpha: np.ndarray      # (N,) [1/rad], used for the Newton Jacobian
    in_range: np.ndarray        # (N,) bool, False -> alpha outside the polar data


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
                                   np.ones(self.n, bool))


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
