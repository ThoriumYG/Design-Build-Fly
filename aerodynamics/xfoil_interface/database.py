"""
PolarDatabase: the single entry point for section polars.

    db = PolarDatabase(XfoilRunner("xfoil"), XfoilSettings(), cache_dir="polar_cache")
    grid = db.get_polar(AirfoilSpec.from_naca("2412"), re_values=[2e5, 3e5, 4e5])
    cl, cd, cm = grid.coefficients(alpha=4.0, re=3.2e5)

You decide which Reynolds numbers to run (see `wing_adapter.re_samples`).
Results are cached per (airfoil, settings, Re) in memory and, optionally, as
.npz files on disk, so re-running the same wing/flight condition while you
develop the lifting-line code does not call XFOIL again. Failed runs are
cached too.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from .airfoil import AirfoilSpec
from .polars import PolarGrid
from .runner import POLAR_COLUMNS, XfoilRunner, XfoilSettings


class PolarDatabase:
    def __init__(self, runner: XfoilRunner, settings: XfoilSettings | None = None,
                 cache_dir: str | Path | None = None, max_gap_fill: int = 2,
                 verbose: bool = False):
        self.runner = runner
        self.settings = settings or XfoilSettings()
        self.cache_dir = Path(cache_dir) if cache_dir else None
        self.max_gap_fill = max_gap_fill
        self.verbose = verbose
        self._mem: dict[tuple[str, str, int], pd.DataFrame] = {}
        self.stats = {"memory_hits": 0, "disk_hits": 0, "xfoil_runs": 0}

    # ------------------------------------------------------------------ public
    def get_polar(self, airfoil: AirfoilSpec, re_values,
                  settings: XfoilSettings | None = None) -> PolarGrid:
        """PolarGrid at exactly these Re values (XFOIL runs only for cache misses)."""
        s = settings or self.settings
        re_values = sorted({float(r) for r in np.atleast_1d(re_values)})
        runs, missing = {}, []
        for r in re_values:
            df = self._lookup(airfoil, s, r)
            if df is None:
                missing.append(r)
            else:
                runs[r] = df
        if missing:
            if self.verbose:
                print(f"[xfoil] {airfoil.name}: running {len(missing)} Re "
                      f"({min(missing):.3g}..{max(missing):.3g})")
            new = self.runner.run(airfoil, missing, s)
            self.stats["xfoil_runs"] += len(missing)
            for r, df in new.items():
                self._store(airfoil, s, r, df)
                runs[r] = df
        return PolarGrid.from_runs(airfoil, s, runs, max_gap=self.max_gap_fill)

    def clear_memory(self):
        self._mem.clear()

    # ----------------------------------------------------------------- caching
    def _key(self, airfoil, s, re_num):
        return airfoil.key, s.key, int(round(re_num))

    def _path(self, key):
        a_key, s_key, re_int = key
        return self.cache_dir / f"{a_key}_{s_key}" / f"re_{re_int:010d}.npz"

    def _lookup(self, airfoil, s, re_num):
        key = self._key(airfoil, s, re_num)
        if key in self._mem:
            self.stats["memory_hits"] += 1
            return self._mem[key]
        if self.cache_dir is not None:
            p = self._path(key)
            if p.exists():
                try:
                    with np.load(p) as d:
                        df = pd.DataFrame(d["data"], columns=POLAR_COLUMNS)
                except Exception:          # corrupt or partial file -> recompute
                    return None
                self._mem[key] = df
                self.stats["disk_hits"] += 1
                return df
        return None

    def _store(self, airfoil, s, re_num, df):
        key = self._key(airfoil, s, re_num)
        self._mem[key] = df
        if self.cache_dir is None:
            return
        p = self._path(key)
        p.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=p.parent, suffix=".tmp")
        with os.fdopen(fd, "wb") as f:
            np.savez(f, data=df[POLAR_COLUMNS].to_numpy(float), airfoil=np.array(airfoil.name))
        os.replace(tmp, p)
