"""
Bridge between WingObject (wing_creation.py) and the polar database.

The geometry is split in two:

  * airfoils   -> AirfoilSpec, the only geometry XFOIL sees
  * stations   -> y, chord, twist, Re per spanwise station of `wing.table`

wing adapter only reads `wing.table`
(columns y_offset, chord_length, twist) and `wing.NACA`, so it works with
Wing, HTP, VTP and VTail alike.

Per-section airfoils: if you add an 'airfoil' column to `wing.table`
(holding an AirfoilSpec or a NACA code per row), it is used automatically
instead of `wing.NACA`.

Reynolds numbers: for one wing at one flight speed, Re varies along
the span due to chord variations. `re_samples` picks log-spaced Re
values covering the Re range of the wing.

The lifting-line bridge then interpolates each
spanwise point to its own Re.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .airfoil import AirfoilSpec
from .database import PolarDatabase
from .polars import PolarGrid

NU_SEA_LEVEL = 1.46e-5     # kinematic viscosity of air, ISA sea level [m^2/s]


def _as_spec(a) -> AirfoilSpec:
    return a if isinstance(a, AirfoilSpec) else AirfoilSpec.from_naca(a)


def wing_airfoils(wing) -> dict[str, AirfoilSpec]:
    """Unique airfoils used on the wing, keyed by AirfoilSpec.key."""
    if "airfoil" in wing.table.columns:
        specs = [_as_spec(a) for a in wing.table["airfoil"]]
    else:
        specs = [AirfoilSpec.from_naca(wing.NACA)]
    return {s.key: s for s in specs}


def wing_stations(wing, velocity: float, nu: float = NU_SEA_LEVEL) -> pd.DataFrame:
    """Spanwise station table (y, chord, twist_deg, airfoil_key, Re), sorted by y."""
    t = wing.table
    if "airfoil" in t.columns:
        keys = [_as_spec(a).key for a in t["airfoil"]]
    else:
        keys = [AirfoilSpec.from_naca(wing.NACA).key] * len(t)
    df = pd.DataFrame({
        "y": t["y_offset"].to_numpy(float),
        "chord": t["chord_length"].to_numpy(float),
        "twist_deg": t["twist"].to_numpy(float),
        "airfoil_key": keys,
        "Re": velocity * t["chord_length"].to_numpy(float) / nu,
    })
    return df.sort_values("y", ignore_index=True)


def re_samples(re_needed, n_re: int = 5, re_floor: float = 3e4) -> np.ndarray:
    """`n_re` log-spaced Reynolds numbers covering min..max of `re_needed`,
    rounded to 3 significant figures. Values below `re_floor` (tiny tip
    chords) are raised to it: XFOIL is unreliable there and the solver
    clamps to the lowest run anyway."""
    r = np.asarray(re_needed, float)
    r = np.maximum(r[np.isfinite(r)], re_floor)

    ## Max and min are extracted from Re number range of the full wing.
    lo, hi = r.min(), r.max()

    # In case the range is very small, just return the geometric mean (1 value).
    if hi / lo < 1.05 or n_re < 2:
        vals = [np.sqrt(lo * hi)]
    else:
        vals = np.geomspace(lo, hi, n_re)
    return np.unique([float(f"{v:.3g}") for v in vals])


def wing_polars(wing, db: PolarDatabase, re_values) -> dict[str, PolarGrid]:
    """PolarGrid at `re_values` for every airfoil on the wing.
    Returns {airfoil_key: PolarGrid}; join to stations via 'airfoil_key'."""
    return {k: db.get_polar(spec, re_values) for k, spec in wing_airfoils(wing).items()}
