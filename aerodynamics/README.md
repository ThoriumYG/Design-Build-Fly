# Aerodynamics

Wing and tail sizing, airfoil selection, lift/drag polars, stability (static margin) and control surfaces.

Workbook sheet: `02_Aerodynamics`. Course reference: `04_Aerodynamics`. All units SI.

## Files

| File | Content |
|---|---|
| `aerodynamics.py` | Team interface: settings (`AeroSettings`, `configure`), the cached wing model (`AeroModel`), Part A outputs, Part B steps, demo report |
| `lifting_line.py` | Nonlinear lifting-line solver (no XFOIL inside) |
| `xfoil_interface.py` | XFOIL driver, polar grids, the cached polar database and the Re lattice |
| `wing_creation.py` | Wing / tail geometry (`Wing`, `VTail`, ...) and XFLR5 export |
| `aero_coefficients.py`, `drag_estimation.py` | Handbook estimates |
| `polar_cache/` | XFOIL results on disk (gitignored, rebuilt automatically) |

## Usage

```python
from aerodynamics import aerodynamics as aero
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN

aero.configure(AERO_SETTINGS)                 # once, before any output
S = aero.wing_area(BASELINE_DESIGN)           # builds the wing, no XFOIL
CL, CD = aero.CLCD_polar(BASELINE_DESIGN)     # XFOIL + lifting line, first time only
```

- XFOIL runs on **one Re grid per wing** for all speeds: the lattice 10^(k/8) (`re_lattice`) covering
  every lifting-line station from `v_envelope_min` (`init.v_stall_ref`, 9.5 m/s) to `v_envelope_max`
  (`init.v_max_min`, 25 m/s). The grid grows by itself when a lower or higher speed is needed;
  existing points never move, so the disk cache keeps hitting. See "Polar data" below.
- `CL_max(dv)` is the wing CL_max **at its own stall speed**: `stall_point(dv)` iterates
  `v_stall = sqrt(2 m g / (rho S CL_max(v_stall)))` to within `stall_tol` (0.1 m/s), with the mass from
  Structures. So `stall_speed(m, S, CL_max(dv))` is the consistent stall speed.
- Wing polars labelled by **Re_ref = V c_MAC / nu**: `wing_polar_family(dv)` (long table: Re_ref, V,
  alpha, CL, CDi, CDp, CD, Cm, L/D, attached) and `polar_family_summary(dv)` (CL_max, CD_min, (L/D)_max
  per Re_ref). `CLCD_polar(dv)` is still the single polar at `polar_velocity` (20 m/s).
- The wing design variables (`wing_root_chord`, `wing_span`, `wing_taper_ratio`, `wing_ellipticity`,
  `wing_tip_twist`, `wing_spar_position`, `wing_NACA`) are exactly the `Wing` arguments.
- One `AeroModel` is built per wing design and cached; other design variables do not rebuild it.
- Set the XFOIL executable with the `XFOIL_PATH` environment variable (default `C:\xfoil\xfoil.exe`),
  or edit `AERO_SETTINGS` in `analysis_and_optimization/baseline_design.py`.
- Demo report: `python -m aerodynamics.aerodynamics [--xfoil PATH] [--no-plot]`

## Polar data: what is stored where

A section polar depends only on the airfoil, the XFOIL settings and Re. Chord and speed enter only
through Re = V c / nu. XFOIL therefore only ever runs at **fixed lattice Reynolds numbers**
(`re_lattice`: 10^(k/8) = ..., 42.2k, 56.2k, 75k, 100k, 133k, 178k, 237k, 316k, 422k, ...), and every
flight condition interpolates between them.

| Level | What | Lifetime |
|---|---|---|
| `polar_cache/<airfoil>_<settings>/re_0000100000.npz` | one XFOIL run: one airfoil, one `XfoilSettings`, one Re (raw converged points) | on disk, between runs |
| `PolarDatabase` memory cache | the same runs, keyed by (airfoil, settings, Re) | one Python process |
| `PolarGrid` | the runs of one airfoil stacked as cl/cd/cm[Re, alpha]; rebuilt from the cache, never saved | while in use |
| `AeroModel` per speed | each lifting-line station's polar interpolated to its own Re (linear in log Re), the solver and the alpha sweep | one Python process |

- A run is reused whenever the same lattice Re is needed again: by another speed, another planform or
  another design with the same airfoil. XFOIL only runs for lattice points not cached yet.
- A new NACA airfoil runs XFOIL once at the lattice points. So does a new tip twist, because the
  XFOIL alpha range (part of `<settings>`) is placed from the twist.
- `build_sections` (one flight condition, used by `tests/test_aero_end_to_end.py`) uses the lattice
  points that bracket that condition only; `AeroModel` uses one grid over the whole envelope.
- Stations below `re_floor` (30k) use the 30k polar. Grid density: `AERO_SETTINGS.re_per_decade` (8,
  neighbouring points 1.33x apart).
- Cache files from before the lattice (e.g. `re_0000105000.npz`, `re_0000127000.npz`) are no longer
  requested; they are harmless and can be deleted.
