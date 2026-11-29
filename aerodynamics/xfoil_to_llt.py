"""
Bridge between step 1 (xfoil_interface) and step 2 (lifting_line).
This is the ONLY module that imports both.

    wing ──► geometry_from_wing ──► LLTGeometry ─────────────────────┐
      │                                  │ chord at control points   │
      │                                  ▼                           ▼
      └──► wing_polars(db, re_samples(Re_cp)) ──► sections_from_polars ──► TabulatedSections ──► LiftingLineSolver

What crosses the boundary (all plain numpy):
  * LLTGeometry: y_edges, y_cp, chord, twist_deg at the solver's control points
  * TabulatedSections: one polar row per control point on XFOIL's alpha grid,
    already interpolated to that point's Re (and blended between airfoils if
    the wing has several), tagged with the FlightCondition it was built for
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from lifting_line import FlightCondition, LLTGeometry, TabulatedSections
from xfoil_interface import PolarDatabase, PolarGrid, re_samples, wing_polars, wing_stations

''' n_panels defined in geometry_from_wing determines the number of control points used in the lifting line solver. This is separately adjustable
from the number of panels used to create the wing table, which defines the geometry of the wing.'''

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
                   n_re: int = 5, re_floor: float = 3e4):
    """Run (or fetch from cache) XFOIL for the Re range this wing sees at this
    flight condition and return (TabulatedSections, polars)."""
    re_values = re_samples(condition.reynolds(geom.chord), n_re=n_re, re_floor=re_floor)
    
    ## calling appropriate polars for each Re value across wing span
    polars = wing_polars(wing, db, re_values)
    stations = wing_stations(wing, condition.velocity, condition.nu)
    return sections_from_polars(geom, stations, polars, condition, re_floor), polars
