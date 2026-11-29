"""
The LLTGeometry class defines the lifting-line discretisation points.

The FlightCondition class stores the parameters for the given flight condition.

Model: straight, unswept lifting line along y (the quarter-chord line), wing
in the x-y plane, freestream along +x. The span is split into N panels, each
carrying one horseshoe vortex of constant strength Gamma_j with trailing legs
at the panel edges. The control point of each panel is where the section
lift is evaluated.

!!! Note. At the moment the pipeline does NOT support dihedral angles. This needs to be
added so that we can calculate also the coefficients for the vtail !!!

Input convention (`LLTGeometry.from_stations`):
  y          station positions [m]. If all y >= 0 the table is taken as a
             half wing (root at y=0, tip at y=b/2) and mirrored; if it
             contains negative y it is used as the full span.
  chord      local chord [m] (may be 0 at the tip)
  twist_deg  local geometric twist [deg], positive nose-up, added to the
             wing angle of attack
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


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
