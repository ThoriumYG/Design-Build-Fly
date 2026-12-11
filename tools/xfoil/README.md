# XFOIL 6.99 (Windows executable)

`windows/xfoil.exe` is the unmodified Windows build of XFOIL 6.99 by Mark Drela and
Harold Youngren (MIT), from the `XFOIL6.99.zip` download on the official XFOIL page:
https://web.mit.edu/drela/Public/web/xfoil/

XFOIL is free software distributed under the GNU General Public License (GPL). The
complete source code is available from the same page (`xfoil6.99.tgz`). It is included
here only so that every Windows user runs the same XFOIL version without installing it.

Used by the aerodynamics through `xfoil_path()` in
`analysis_and_optimization/baseline_design.py`. To use another copy (or on macOS/Linux),
set the `XFOIL_PATH` environment variable, see the main README.

Do not replace this file casually: changing the XFOIL version changes the polars, so
everybody's results change. If you do, delete `aerodynamics/polar_cache/`.

## Linux

On Linux, `analysis_and_optimization/baseline_design.py` uses
`tools/xfoil/linux/xfoil`, a small launcher that runs the bundled Windows XFOIL
binary through Wine. Wine must be installed and available on `PATH`. An explicit
`XFOIL_PATH` environment variable takes precedence.
