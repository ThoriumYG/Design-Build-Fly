"""
XFOIL interface: airfoil specs, the XFOIL driver, polar grids, a cached polar
database and the adapter that reads a WingObject (wing_creation.py).

Sections of this file:
  airfoil       - AirfoilSpec (NACA 4-digit)
  runner        - XfoilSettings, XfoilRunner, read_polar_file
  polars        - PolarGrid, SectionPolar
  database      - PolarDatabase (memory + disk cache)
  wing_adapter  - wing_airfoils, wing_stations, re_lattice, xfoil_settings_for, wing_polars
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
from functools import cached_property
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

__all__ = ["AirfoilSpec", "PolarDatabase", "PolarGrid", "SectionPolar", "XfoilRunner",
           "XfoilSettings", "read_polar_file", "re_lattice", "wing_airfoils",
           "wing_polars", "wing_stations", "xfoil_settings_for"]


# ============================================================================
# airfoil
# ============================================================================
# Airfoil definition passed to XFOIL: NACA 4-digit sections only.
#
# An AirfoilSpec is the *only* geometry XFOIL needs. Planform data (chord, twist,
# span position) never goes to XFOIL; chord only enters through the Reynolds
# number, which the database handles. XFOIL generates NACA 4-digit sections
# internally, so no coordinate file is necessary to be written.

class AirfoilSpec:
    """NACA 4-digit airfoil with a stable hash `key` for caching."""

    def __init__(self, naca: str):
        self.naca = naca
        self.name = f"NACA {naca}"
        # same key scheme as before, so existing disk caches stay valid
        self.key = hashlib.sha1(f"naca:{naca}".encode()).hexdigest()[:16]

    @classmethod
    def from_naca(cls, code: str | int | "AirfoilSpec") -> "AirfoilSpec":
        """Accepts 2412, 12 (-> 0012), '2412', 'NACA 2412' or an AirfoilSpec."""
        if isinstance(code, AirfoilSpec):
            return code
        digits = f"{code:04d}" if isinstance(code, int) else \
            "".join(ch for ch in str(code) if ch.isdigit())
        if len(digits) != 4:
            raise ValueError(f"NACA code must have 4 digits, got {code!r}")
        return cls(digits)

    def xfoil_load_commands(self) -> list[str]:
        """Commands that put this airfoil into XFOIL's buffer."""
        return [f"NACA {self.naca}"]

    @property
    def max_camber(self) -> float:
        """m: maximum camber as a fraction of chord (first digit / 100)."""
        return int(self.naca[0]) / 100.0

    @property
    def camber_position(self) -> float:
        """p: chordwise position of maximum camber (second digit / 10)."""
        return int(self.naca[1]) / 10.0

    @property
    def is_symmetric(self) -> bool:
        return self.max_camber == 0.0 or self.camber_position == 0.0

    def alpha_L0_thin(self) -> float:
        """Zero-lift angle [deg] from thin-airfoil theory for the NACA 4-digit
        camber line:  alpha_L0 = -1/pi * int_0^pi dz/dx (cos(theta) - 1) d theta,
        with x = (1 - cos(theta)) / 2. Thickness does not enter.
        Used to place the XFOIL and wing alpha ranges, not as a result."""
        if self.is_symmetric:
            return 0.0
        from scipy.integrate import quad
        m, p = self.max_camber, self.camber_position

        def integrand(theta):
            x = 0.5 * (1.0 - np.cos(theta))
            slope = 2 * m / p**2 * (p - x) if x < p else 2 * m / (1 - p)**2 * (p - x)
            return slope * (np.cos(theta) - 1.0)

        theta_p = np.arccos(1.0 - 2.0 * p)
        total = quad(integrand, 0.0, theta_p)[0] + quad(integrand, theta_p, np.pi)[0]
        return float(np.degrees(-total / np.pi))

    def __repr__(self):
        return f"AirfoilSpec({self.name!r}, key={self.key})"

    def __eq__(self, other):
        return isinstance(other, AirfoilSpec) and other.key == self.key

    def __hash__(self):
        return hash(self.key)


# ============================================================================
# runner
# ============================================================================
# Low-level XFOIL driver (subprocess + stdin command script).
#
# Design choices
#   * One XFOIL session handles several Reynolds numbers (`RE` + `INIT` between
#     them) so the airfoil is loaded and paneled once.
#   * Each Re is swept twice from `alpha_start`: upward to `alpha_max` (stall
#     side) and, after re-initialising the boundary layer, downward to
#     `alpha_min`. Starting near zero lift converges far more reliably than
#     starting at a large negative angle.
#   * Sessions run in isolated temp dirs (RAM disk /dev/shm when available) and
#     in parallel threads; each is a separate OS process, so a crash or hang only
#     loses that chunk.
#   * A Re that comes back nearly empty is retried once in a fresh session.
#   * XFOIL sometimes hangs on a diverged point and goes silent: a session is
#     killed after `hang_timeout` s without output (or 10 s + timeout_per_re
#     per Re in total); points written before are kept, lost branches retried.
#   * A single lost branch (e.g. the downward sweep after a failed restart) is
#     retried on its own in a fresh session, from slightly shifted start angles.
#   * Symmetric sections only run the upward branch from 0 deg; the negative
#     side is mirrored (cl, cm odd; cd even; top/bottom transition swapped).
#   * `INIT` is never sent before the first solution exists: doing so leaves
#     XFOIL in a NaN state for the rest of the session.
#   * Use xfoil_settings_for() to place alpha_start at each airfoil's zero-lift
#     angle and alpha_min below it.

POLAR_COLUMNS = ["alpha", "CL", "CD", "CDp", "CM", "Top_Xtr", "Bot_Xtr"]
CACHE_FORMAT_VERSION = 2   # 2: branch retry + mirroring (invalidates older caches)
BRANCH_RETRY_OFFSETS = (-1, 2, -2)   # start-angle shifts for a lost branch [alpha steps]


@dataclass(frozen=True)
class XfoilSettings:
    """Everything that changes XFOIL's answer. Hashed into the cache key."""
    alpha_min: float = -6.0
    alpha_max: float = 18.0
    alpha_step: float = 0.5
    alpha_start: float = 0.0
    mach: float = 0.0
    ncrit: float = 9.0
    xtr_top: float = 1.0      # forced transition x/c, 1.0 = free transition
    xtr_bot: float = 1.0
    n_panels: int = 160
    max_iter: int = 100

    def alpha_grid(self) -> np.ndarray:
        n = int(round((self.alpha_max - self.alpha_min) / self.alpha_step))
        return np.round(self.alpha_min + self.alpha_step * np.arange(n + 1), 6)

    @property
    def key(self) -> str:
        payload = json.dumps({**asdict(self), "_v": CACHE_FORMAT_VERSION}, sort_keys=True)
        return hashlib.sha1(payload.encode()).hexdigest()[:12]


class XfoilRunner:
    """Runs XFOIL for one airfoil over a list of Reynolds numbers."""

    def __init__(self, xfoil_path: str = "xfoil", max_workers: int | None = None,
                 timeout_per_re: float = 20.0, min_points_fraction: float = 0.3,
                 workdir_root: str | Path | None = None, keep_files: bool = False,
                 hang_timeout: float = 3.0):
        exe = shutil.which(xfoil_path) or (xfoil_path if Path(xfoil_path).is_file() else None)
        if exe is None:
            raise FileNotFoundError(f"XFOIL executable not found: {xfoil_path!r}")
        self.xfoil_path = exe
        self.max_workers = max_workers or max(1, (os.cpu_count() or 2) - 1)
        self.timeout_per_re = timeout_per_re
        self.min_points_fraction = min_points_fraction
        self.hang_timeout = hang_timeout       # s without XFOIL output -> killed
        if workdir_root is None and os.access("/dev/shm", os.W_OK):
            workdir_root = "/dev/shm"          # RAM disk on Linux
        self.workdir_root = workdir_root
        self.keep_files = keep_files

    # ------------------------------------------------------------------ public
    def run(self, airfoil: AirfoilSpec, re_list, settings: XfoilSettings
            ) -> dict[float, pd.DataFrame]:
        """Return {Re: DataFrame(POLAR_COLUMNS)} of converged points only.
        A Re with no converged points maps to an empty DataFrame."""
        re_list = [float(r) for r in re_list]
        if not re_list:
            return {}
        symmetric = airfoil.is_symmetric
        a0 = 0.0 if symmetric else settings.alpha_start
        branches = ("up",) if symmetric else ("up", "down")
        n_chunks = min(self.max_workers, len(re_list))
        chunks = [[float(x) for x in c] for c in np.array_split(np.array(re_list), n_chunks)]

        results: dict[float, pd.DataFrame] = {}
        with ThreadPoolExecutor(max_workers=n_chunks) as pool:
            for part in pool.map(lambda c: self._session(airfoil, c, settings, branches, a0),
                                 chunks):
                results.update(part)

        # retry sparse results individually (a NaN or hang mid-session can
        # wipe out the remaining Re of that chunk)
        n_grid = len(settings.alpha_grid())
        sparse = [r for r in re_list
                  if len(results.get(r, ())) < self.min_points_fraction * n_grid]
        if sparse and len(re_list) > 1:
            with ThreadPoolExecutor(max_workers=min(self.max_workers, len(sparse))) as pool:
                for part in pool.map(lambda r: self._session(airfoil, [r], settings, branches, a0),
                                     sparse):
                    for r, df in part.items():
                        if len(df) > len(results.get(r, ())):
                            results[r] = df

        # retry single lost branches (typically the downward sweep after a
        # failed restart at alpha_start), one Re per fresh session
        todo = [(r, b) for r in re_list for b in branches
                if self._branch_failed(results.get(r, _empty()), b, settings, a0)]
        if todo:
            with ThreadPoolExecutor(max_workers=min(self.max_workers, len(todo))) as pool:
                for r, df in pool.map(lambda rb: (rb[0], self._retry_branch(
                        airfoil, rb[0], rb[1], settings, a0, results.get(rb[0], _empty()))), todo):
                    results[r] = _merge(results.get(r, _empty()), df)

        out = {r: results.get(r, _empty()) for r in re_list}
        if symmetric:
            out = {r: _mirror(df) for r, df in out.items()}
        return out

    # ----------------------------------------------------------------- private
    def _branch_failed(self, df, branch, s: XfoilSettings, a0) -> bool:
        """True if fewer than min_points_fraction of the branch's grid points converged."""
        grid = s.alpha_grid()
        if branch == "up":
            expected = np.sum(grid >= a0 - 1e-9)
            got = np.sum(df["alpha"].to_numpy() >= a0 - 1e-9) if len(df) else 0
        else:
            expected = np.sum(grid < a0 - 1e-9)
            got = np.sum(df["alpha"].to_numpy() < a0 - 1e-9) if len(df) else 0
        return expected > 0 and got < self.min_points_fraction * expected

    def _retry_branch(self, airfoil, re_num, branch, s: XfoilSettings, a0, have):
        """Re-run one branch of one Re from shifted start angles until it fills."""
        df = have
        for k in BRANCH_RETRY_OFFSETS:
            start = float(np.clip(a0 + k * s.alpha_step, s.alpha_min, s.alpha_max))
            new = self._session(airfoil, [re_num], s, (branch,), start)[re_num]
            df = _merge(df, new)
            if not self._branch_failed(df, branch, s, a0):
                break
        return df

    def _run_xfoil(self, tmp: Path, script: list[str], timeout: float):
        """Run one XFOIL process in `tmp`. XFOIL prints every iteration; a hung
        XFOIL (diverged point, CD = inf) goes silent. The process is killed when
        its output has not grown for `hang_timeout` s, or after `timeout` s.
        Polar lines written before that are kept."""
        (tmp / "input.txt").write_text("\n".join(script) + "\n")
        log_path = tmp / "xfoil.log"
        with open(tmp / "input.txt") as stdin, open(log_path, "w") as log:
            proc = subprocess.Popen([self.xfoil_path], stdin=stdin, stdout=log,
                                    stderr=subprocess.STDOUT, cwd=tmp)
            start = last_change = time.monotonic()
            last_size = -1
            while proc.poll() is None:
                time.sleep(0.05)
                now = time.monotonic()
                size = log_path.stat().st_size
                if size != last_size:
                    last_size, last_change = size, now
                if now - last_change > self.hang_timeout or now - start > timeout:
                    proc.kill()
                    proc.wait()
                    break

    def _session(self, airfoil, re_list, s: XfoilSettings, branches=("up", "down"),
                 a0: float | None = None) -> dict[float, pd.DataFrame]:
        tmp = Path(tempfile.mkdtemp(prefix="xf_", dir=self.workdir_root))
        try:
            files = [(f"u{i:02d}.pol", f"d{i:02d}.pol") for i in range(len(re_list))]
            script = self._script(airfoil.xfoil_load_commands(), re_list, s, files,
                                  branches, s.alpha_start if a0 is None else a0)
            self._run_xfoil(tmp, script, timeout=10 + self.timeout_per_re * len(re_list))

            out = {}
            for re_num, (up, dn) in zip(re_list, files):
                frames = [f for f in (read_polar_file(tmp / up), read_polar_file(tmp / dn))
                          if not f.empty]
                if frames:
                    df = (pd.concat(frames, ignore_index=True)
                            .drop_duplicates("alpha", keep="first")
                            .sort_values("alpha", ignore_index=True))
                else:
                    df = _empty()
                out[re_num] = df
            return out
        finally:
            if not self.keep_files:
                shutil.rmtree(tmp, ignore_errors=True)

    @staticmethod
    def _script(load_cmds, re_list, s: XfoilSettings, files, branches=("up", "down"),
                a0: float | None = None) -> list[str]:
        a0 = s.alpha_start if a0 is None else a0
        step = abs(s.alpha_step)
        cmd = ["PLOP", "G F", "",                     # graphics off
               *load_cmds,
               "PPAR", f"N {s.n_panels}", "", "",     # re-panel
               "OPER",
               f"ITER {s.max_iter}",
               "VPAR", f"N {s.ncrit}", f"XTR {s.xtr_top} {s.xtr_bot}", "",
               f"MACH {s.mach}",
               f"VISC {re_list[0]:.0f}"]
        solved = False
        for i, re_num in enumerate(re_list):
            up, dn = files[i]
            if i > 0:
                cmd.append(f"RE {re_num:.0f}")
                if solved:
                    cmd.append("INIT")
            if "up" in branches and s.alpha_max > a0:
                cmd += [f"ALFA {a0}",                          # warm-up point
                        "PACC", up, "",
                        f"ASEQ {a0} {s.alpha_max} {step}",
                        "PACC"]
                solved = True
            if "down" in branches and s.alpha_min < a0:
                if solved:
                    cmd.append("INIT")
                cmd += [f"ALFA {a0}",
                        "PACC", dn, "",
                        f"ASEQ {a0} {s.alpha_min} {-step}",
                        "PACC"]
                solved = True
        cmd += ["", "QUIT"]
        return cmd


def read_polar_file(path: Path) -> pd.DataFrame:
    """Parse an XFOIL PACC polar file into a DataFrame."""
    if not path.exists():
        return _empty()
    lines = path.read_text(errors="replace").splitlines()
    try:
        dash = next(i for i, l in enumerate(lines) if l.strip().startswith("------"))
    except StopIteration:
        return _empty()
    rows = []
    for line in lines[dash + 1:]:
        parts = line.split()
        if len(parts) < len(POLAR_COLUMNS):
            continue
        try:
            rows.append([float(p) for p in parts[:len(POLAR_COLUMNS)]])
        except ValueError:          # '******' overflow fields etc.
            continue
    df = pd.DataFrame(rows, columns=POLAR_COLUMNS) if rows else _empty()
    return df[np.isfinite(df[["CL", "CD", "CM"]]).all(axis=1)].reset_index(drop=True)


def _empty() -> pd.DataFrame:
    return pd.DataFrame({c: pd.Series(dtype=float) for c in POLAR_COLUMNS})


def _merge(a: pd.DataFrame, b: pd.DataFrame) -> pd.DataFrame:
    """Union of two polars; points already in `a` win."""
    frames = [f for f in (a, b) if len(f)]
    if not frames:
        return _empty()
    return (pd.concat(frames, ignore_index=True)
              .drop_duplicates("alpha", keep="first")
              .sort_values("alpha", ignore_index=True))


def _mirror(df: pd.DataFrame) -> pd.DataFrame:
    """Symmetric section: add -alpha points from the alpha >= 0 data
    (CL, CM odd; CD, CDp even; top and bottom transition swapped)."""
    pos = df[df["alpha"] > 0]
    if pos.empty:
        return df
    neg = pd.DataFrame({"alpha": -pos["alpha"].to_numpy(), "CL": -pos["CL"].to_numpy(),
                        "CD": pos["CD"].to_numpy(), "CDp": pos["CDp"].to_numpy(),
                        "CM": -pos["CM"].to_numpy(), "Top_Xtr": pos["Bot_Xtr"].to_numpy(),
                        "Bot_Xtr": pos["Top_Xtr"].to_numpy()})
    return _merge(df[df["alpha"] >= 0], neg)


# ============================================================================
# polars
# ============================================================================
# PolarGrid: one airfoil's 2D polars on a regular (Re, alpha) grid.
# SectionPolar: a 1D slice of it at one Re (what the lifting-line bridge uses).
#
#   * cl, cd, cm are (n_re, n_alpha) arrays; NaN where XFOIL did not converge.
#   * Short interior gaps (isolated failed points) are filled linearly in alpha;
#     `converged` keeps the raw mask so you can tell real from filled points.
#   * Queries interpolate linearly in (log Re, alpha). Re outside the grid is
#     clamped to the nearest end, alpha outside the converged range gives NaN
#     (no post-stall model is applied here).

@dataclass(frozen=True)
class SectionPolar:
    """One airfoil at one Reynolds number: plain arrays, alpha in degrees.
    cl/cd/cm are NaN where XFOIL did not converge (usually beyond stall)."""
    airfoil_name: str
    re: float
    alpha_deg: np.ndarray
    cl: np.ndarray
    cd: np.ndarray
    cm: np.ndarray


class PolarGrid:
    def __init__(self, airfoil_name: str, airfoil_key: str, settings_key: str,
                 re: np.ndarray, alpha: np.ndarray, cl: np.ndarray, cd: np.ndarray,
                 cm: np.ndarray, converged: np.ndarray):
        order = np.argsort(re)
        self.airfoil_name = airfoil_name
        self.airfoil_key = airfoil_key
        self.settings_key = settings_key
        self.re = np.asarray(re, float)[order]
        self.alpha = np.asarray(alpha, float)
        self.cl = np.asarray(cl, float)[order]
        self.cd = np.asarray(cd, float)[order]
        self.cm = np.asarray(cm, float)[order]
        self.converged = np.asarray(converged, bool)[order]
        self._summaries: dict[tuple, pd.DataFrame] = {}

    # ------------------------------------------------------------ construction
    @classmethod
    def from_runs(cls, airfoil, settings, runs: dict[float, pd.DataFrame],
                  max_gap: int = 2) -> "PolarGrid":
        """Assemble from {Re: DataFrame} as returned by XfoilRunner / the cache."""
        alpha = settings.alpha_grid()
        re = np.array(sorted(runs))
        shape = (len(re), len(alpha))
        cl, cd, cm = (np.full(shape, np.nan) for _ in range(3))
        for i, r in enumerate(re):
            df = runs[r]
            if df.empty:
                continue
            idx = np.rint((df["alpha"].values - alpha[0]) / settings.alpha_step).astype(int)
            ok = (idx >= 0) & (idx < len(alpha))
            ok &= np.abs(alpha[np.clip(idx, 0, len(alpha) - 1)] - df["alpha"].values) \
                < 0.25 * settings.alpha_step
            cl[i, idx[ok]] = df["CL"].values[ok]
            cd[i, idx[ok]] = df["CD"].values[ok]
            cm[i, idx[ok]] = df["CM"].values[ok]
        converged = np.isfinite(cl)
        for arr in (cl, cd, cm):
            _fill_interior_gaps(alpha, arr, max_gap)
        return cls(airfoil.name, airfoil.key, settings.key, re, alpha, cl, cd, cm, converged)

    # ------------------------------------------------------------ interpolation
    @cached_property
    def _interpolators(self):
        if len(self.re) == 1:
            return None
        pts = (np.log(self.re), self.alpha)
        return {k: RegularGridInterpolator(pts, getattr(self, k), bounds_error=False,
                                           fill_value=np.nan)
                for k in ("cl", "cd", "cm")}

    def coefficients(self, alpha, re):
        """Section (cl, cd, cm) at alpha [deg] and Re. Inputs broadcast together."""
        alpha, re = np.broadcast_arrays(np.asarray(alpha, float), np.asarray(re, float))
        if self._interpolators is None:
            out = [np.interp(alpha, self.alpha, getattr(self, k)[0], left=np.nan, right=np.nan)
                   for k in ("cl", "cd", "cm")]
        else:
            log_re = np.log(np.clip(re, self.re[0], self.re[-1]))
            pts = np.column_stack([log_re.ravel(), alpha.ravel()])
            out = [self._interpolators[k](pts).reshape(alpha.shape) for k in ("cl", "cd", "cm")]
        return tuple(o if o.ndim else float(o) for o in out)

    def at_re(self, re: float) -> "SectionPolar":
        """1D polar (on this grid's alpha points) at one Reynolds number,
        linear in log Re, clamped at the grid ends.

        Per alpha, only the runs that converged there are used: an isolated
        failed run is bridged by its valid neighbours. A point is NaN only if
        `re` lies outside the Re range of the runs that converged at that alpha
        (e.g. beyond stall at the low-Re end), so no extrapolation in Re."""
        re = float(re)
        if len(self.re) == 1:
            return SectionPolar(self.airfoil_name, re, self.alpha.copy(),
                                self.cl[0].copy(), self.cd[0].copy(), self.cm[0].copy())
        lr = np.log(self.re)
        x = float(np.clip(np.log(re), lr[0], lr[-1]))
        valid = np.isfinite(self.cl) & np.isfinite(self.cd) & np.isfinite(self.cm)

        def mix(a):
            out = np.full(a.shape[1], np.nan)
            for j in range(a.shape[1]):
                ok = valid[:, j]
                if ok.any() and lr[ok][0] - 1e-12 <= x <= lr[ok][-1] + 1e-12:
                    out[j] = np.interp(x, lr[ok], a[ok, j])
            return out
        return SectionPolar(self.airfoil_name, re, self.alpha.copy(),
                            mix(self.cl), mix(self.cd), mix(self.cm))

    # ------------------------------------------------------------ derived data
    def summary(self, linear_window=(-2.0, 6.0)) -> pd.DataFrame:
        """One row per Re: cl_max, alpha_stall, lift slope, zero-lift angle,
        cd_min, (L/D)_max and moment data. Uses converged points only."""
        key = tuple(linear_window)
        if key not in self._summaries:
            rows = [self._row_summary(i, linear_window) for i in range(len(self.re))]
            self._summaries[key] = pd.DataFrame(rows)
        return self._summaries[key]

    def scalar_at(self, name: str, re, linear_window=(-2.0, 6.0)):
        """Interpolate a summary column (e.g. 'cl_max') to arbitrary Re, linear
        in log Re, clamped at the grid ends."""
        s = self.summary(linear_window)
        ok = np.isfinite(s[name].values)
        if not ok.any():
            return np.full(np.shape(re), np.nan)
        x = np.log(s["Re"].values[ok])
        return np.interp(np.log(np.asarray(re, float)), x, s[name].values[ok])

    def _row_summary(self, i, window):
        m = self.converged[i]
        a, cl, cd, cm = self.alpha[m], self.cl[i, m], self.cd[i, m], self.cm[i, m]
        row = {"Re": self.re[i], "n_converged": int(m.sum()),
               "converged_fraction": float(m.mean())}
        nan = np.nan
        if len(a) < 3:
            return {**row, **dict.fromkeys(
                ["cl_max", "alpha_cl_max", "cl_max_is_peak", "cl_alpha_per_deg",
                 "cl_alpha_per_rad", "alpha_L0", "cl0", "cm_alpha_per_deg", "cm0",
                 "cd_min", "cl_at_cd_min", "ld_max", "alpha_ld_max", "cl_at_ld_max"], nan)}

        j = int(np.argmax(cl))
        a_max, cl_max = _refined_extremum(a, cl, j)
        row.update(cl_max=cl_max, alpha_cl_max=a_max,
                   # False -> CL was still rising at the last converged point:
                   # XFOIL gave up before stall or alpha_max is too low.
                   cl_max_is_peak=bool(j < len(a) - 1))

        w = (a >= window[0]) & (a <= window[1])
        if w.sum() >= 3:
            slope, icpt = np.polyfit(a[w], cl[w], 1)
            alpha_l0 = -icpt / slope
            row.update(cl_alpha_per_deg=slope, cl_alpha_per_rad=np.degrees(slope),
                       alpha_L0=alpha_l0, cl0=icpt,
                       cm_alpha_per_deg=np.polyfit(a[w], cm[w], 1)[0],
                       cm0=float(np.interp(alpha_l0, a, cm)))
        else:
            row.update(cl_alpha_per_deg=nan, cl_alpha_per_rad=nan, alpha_L0=nan,
                       cl0=nan, cm_alpha_per_deg=nan, cm0=nan)

        k = int(np.argmin(cd))
        _, neg_cdmin = _refined_extremum(a, -cd, k)
        row.update(cd_min=-neg_cdmin, cl_at_cd_min=cl[k])

        pos = cl > 0
        if pos.any():
            ld = np.where(pos, cl / cd, -np.inf)
            k = int(np.argmax(ld))
            a_ld, ld_max = _refined_extremum(a, ld, k)
            row.update(ld_max=ld_max, alpha_ld_max=a_ld, cl_at_ld_max=float(np.interp(a_ld, a, cl)))
        else:
            row.update(ld_max=nan, alpha_ld_max=nan, cl_at_ld_max=nan)
        return row

    # ------------------------------------------------------------ export / io
    def to_dataframe(self) -> pd.DataFrame:
        """Long format (one row per Re/alpha) for CSV export or plotting."""
        R, A = np.meshgrid(self.re, self.alpha, indexing="ij")
        return pd.DataFrame({"airfoil": self.airfoil_name, "Re": R.ravel(), "alpha": A.ravel(),
                             "CL": self.cl.ravel(), "CD": self.cd.ravel(), "CM": self.cm.ravel(),
                             "converged": self.converged.ravel()})

    def save(self, path: str | Path):
        meta = json.dumps({"airfoil_name": self.airfoil_name, "airfoil_key": self.airfoil_key,
                           "settings_key": self.settings_key})
        np.savez_compressed(path, re=self.re, alpha=self.alpha, cl=self.cl, cd=self.cd,
                            cm=self.cm, converged=self.converged, meta=np.array(meta))

    @classmethod
    def load(cls, path: str | Path) -> "PolarGrid":
        with np.load(path) as d:
            meta = json.loads(str(d["meta"]))
            return cls(re=d["re"], alpha=d["alpha"], cl=d["cl"], cd=d["cd"], cm=d["cm"],
                       converged=d["converged"], **meta)

    def __repr__(self):
        return (f"PolarGrid({self.airfoil_name!r}, Re {self.re.min():.3g}..{self.re.max():.3g} "
                f"[{len(self.re)}], alpha {self.alpha[0]}..{self.alpha[-1]} "
                f"[{len(self.alpha)}], converged {self.converged.mean():.0%})")


# ---------------------------------------------------------------- helpers
def _fill_interior_gaps(x, arr, max_gap):
    """In-place: linearly fill NaN runs of length <= max_gap that have valid
    data on both sides. Leading/trailing NaNs (e.g. beyond stall) stay NaN."""
    for row in arr:
        ok = np.isfinite(row)
        if ok.sum() < 2:
            continue
        idx = np.flatnonzero(ok)
        for lo, hi in zip(idx[:-1], idx[1:]):
            if 1 < hi - lo <= max_gap + 1:
                row[lo + 1:hi] = np.interp(x[lo + 1:hi], [x[lo], x[hi]], [row[lo], row[hi]])


def _refined_extremum(x, y, i):
    """Refine the discrete maximum at index i with a parabola through its
    neighbours. Falls back to the raw point at the array ends."""
    if 0 < i < len(x) - 1:
        c2, c1, c0 = np.polyfit(x[i - 1:i + 2], y[i - 1:i + 2], 2)
        if c2 < 0:
            xv = -c1 / (2 * c2)
            if x[i - 1] <= xv <= x[i + 1]:
                return float(xv), float(c0 + c1 * xv + c2 * xv ** 2)
    return float(x[i]), float(y[i])


# ============================================================================
# database
# ============================================================================
# PolarDatabase: the single entry point for section polars.
#
#     db = PolarDatabase(XfoilRunner("xfoil"), XfoilSettings(), cache_dir="polar_cache")
#     grid = db.get_polar(AirfoilSpec.from_naca("2412"), re_values=[2e5, 3e5, 4e5])
#     cl, cd, cm = grid.coefficients(alpha=4.0, re=3.2e5)
#
# You decide which Reynolds numbers to run; the wing code always asks for
# points of the fixed lattice `wing_adapter.re_lattice`, so the same Re values
# come back for every speed and every wing.
# Results are cached per (airfoil, settings, Re) in memory and, optionally, as
# .npz files on disk (one file per Re: polar_cache/<airfoil>_<settings>/re_*.npz).
# XFOIL only runs for Re values not cached yet. Failed runs are cached too.

class PolarDatabase:
    def __init__(self, runner: XfoilRunner, settings: XfoilSettings | None = None,
                 cache_dir: str | Path | None = None, max_gap_fill: int = 4,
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


# ============================================================================
# wing_adapter
# ============================================================================
# Bridge between WingObject (wing_creation.py) and the polar database.
#
# The geometry is split in two:
#
#   * airfoils   -> AirfoilSpec, the only geometry XFOIL sees
#   * stations   -> y, chord, twist, Re per spanwise station of `wing.table`
#
# wing adapter only reads `wing.table`
# (columns y_offset, chord_length, twist) and `wing.NACA`, so it works with
# Wing, HTP, VTP and VTail alike.
#
# Per-section airfoils: if you add an 'airfoil' column to `wing.table`
# (holding an AirfoilSpec or a NACA code per row), it is used automatically
# instead of `wing.NACA`.
#
# Reynolds numbers: Re = V c / nu varies along the span (chord) and with the
# flight speed. XFOIL runs only at the fixed lattice values of `re_lattice`
# (10^(k/8): ..., 75k, 100k, 133k, 178k, ...) that bracket the Re range needed;
# the lifting-line bridge then interpolates each spanwise point to its own Re
# (linear in log Re). A polar depends only on airfoil, XFOIL settings and Re,
# so one set of lattice runs serves every wing and speed with that airfoil.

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


def re_lattice(lo: float, hi: float, per_decade: int = 8, re_floor: float = 3e4) -> np.ndarray:
    """Reynolds numbers on the fixed log lattice 10^(k / per_decade) (rounded to
    3 significant figures) that cover lo..hi: from the lattice point at or below
    lo up to the one at or above hi.

    The points depend only on k, so widening lo..hi only adds points and never
    moves existing ones: the polar cache keeps hitting when an envelope grows.
    lo is raised to re_floor first (XFOIL is unreliable below it); a lattice
    point below re_floor is replaced by re_floor itself."""
    lo = max(float(lo), re_floor)
    hi = max(float(hi), lo)
    k_lo = int(np.floor(np.log10(lo) * per_decade + 1e-9))
    k_hi = int(np.ceil(np.log10(hi) * per_decade - 1e-9))
    vals = [float(f"{10 ** (k / per_decade):.3g}") for k in range(k_lo, k_hi + 1)]
    vals = [max(v, float(re_floor)) for v in vals]
    return np.unique(vals)


def xfoil_settings_for(specs, template: XfoilSettings, margin_below: float
                       ) -> dict[str, XfoilSettings]:
    """XfoilSettings per airfoil of one wing, placed around each airfoil's
    thin-airfoil zero-lift angle alpha_L0:

      alpha_start = alpha_L0 of that airfoil (both sweeps start near zero lift)
      alpha_min   = min over the wing's airfoils of alpha_L0 - margin_below
                    (shared, so every airfoil of the wing has the same alpha grid)
      alpha_max   = template.alpha_max

    All values are rounded onto the template's alpha_step grid.
    specs: {key: AirfoilSpec} (see wing_airfoils)."""
    from dataclasses import replace
    step = template.alpha_step
    a_l0 = {k: s.alpha_L0_thin() for k, s in specs.items()}
    alpha_min = round(float(np.floor((min(a_l0.values()) - margin_below) / step) * step), 6)
    out = {}
    for k, a in a_l0.items():
        start = round(float(np.round(a / step) * step), 6) + 0.0   # + 0.0: no -0.0 in the key
        out[k] = replace(template, alpha_min=alpha_min, alpha_start=start)
    return out


def wing_polars(wing, db: PolarDatabase, re_values,
                settings: dict[str, XfoilSettings] | None = None) -> dict[str, PolarGrid]:
    """PolarGrid at `re_values` for every airfoil on the wing.
    settings: {airfoil_key: XfoilSettings} (see xfoil_settings_for); None = db default.
    Returns {airfoil_key: PolarGrid}; join to stations via 'airfoil_key'."""
    settings = settings or {}
    return {k: db.get_polar(spec, re_values, settings=settings.get(k))
            for k, spec in wing_airfoils(wing).items()}
