# Aerodynamics

Wing and tail sizing, airfoil selection, lift/drag polars, stability (static margin) and control surfaces.

Workbook sheet: `02_Aerodynamics`. Course reference: `04_Aerodynamics`. All units SI.

## Files

| File | Content |
|---|---|
| `aerodynamics.py` | Team interface: settings (`AeroSettings`, `configure`), the cached wing model (`AeroModel`), Part A outputs, Part B steps, demo report |
| `lifting_line.py` | Nonlinear lifting-line solver (no XFOIL inside) |
| `xfoil_interface.py` | XFOIL driver, polar grids and the cached polar database |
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

- The wing design variables (`wing_root_chord`, `wing_span`, `wing_taper_ratio`, `wing_ellipticity`,
  `wing_tip_twist`, `wing_spar_position`, `wing_NACA`) are exactly the `Wing` arguments.
- One `AeroModel` is built per wing design and cached; other design variables do not rebuild it.
- Set the XFOIL executable with the `XFOIL_PATH` environment variable (default `C:\xfoil\xfoil.exe`),
  or edit `AERO_SETTINGS` in `analysis_and_optimization/baseline_design.py`.
- Demo report: `python -m aerodynamics.aerodynamics [--xfoil PATH] [--no-plot]`
