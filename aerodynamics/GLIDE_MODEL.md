# Preliminary glide and sink polars

The standalone study estimates steady, straight, unpowered descent in still
air. It compares an isolated-wing reference and an estimated-aircraft model
at the same assumed total aircraft mass. Both currently use main-wing lift.
The estimated aircraft uses the existing additional equivalent drag area.
Moment equilibrium, achievable trim and control authority remain unevaluated.

## Conventions and force balance

True airspeed (V) is along the flight path. Drag acts opposite the
velocity and lift acts normal to it with a positive upward component.
The glide angle (gamma) is measured down from horizontal. Sink rate is
positive downward. Horizontal speed is the still-air horizontal component
of airspeed. Angles in the generic result are in radians for the glide
angle and degrees for optional aerodynamic angle-of-attack metadata.
Forces, areas, mass and speeds use SI units.

G01 and G02 give the steady-glide balance. Resolving weight normal and
parallel to the flight path gives the two component equations below.
Squaring and adding them gives the project equation for finding the
operating point from aerodynamic data. The numerical inversion is also a
project derivation.

```text
q = 0.5 rho V²                     W = mass g
L = q S CL                         D = q S CD
L = W cos(gamma)                   D = W sin(gamma)
hypot(L, D) = W

gamma = atan2(D, L)
glide_ratio = L / D
sink_rate = V sin(gamma)
horizontal_speed = V cos(gamma)
```

The implementation independently checks both component balances and
`sink_rate = V D / W`. For a feasible level-flight solution at the same
speed, it also records the comparison `P_level / W`. Level-flight power
uses the corresponding reference's drag. That comparison assumes the
level-flight operating lift, whereas the glide calculation uses the exact
translational force balance.

## Data contracts

| Interface | Contract |
|---|---|
| `GlideInputs` | Positive finite assumed mass, reference area, density and gravity, with aerodynamic model ID, display label, source provenance and limitations. Equivalent drag area is optional metadata in the generic model. |
| `GlideSample` and `GlideSweep` | At each positive finite true airspeed, the provider supplies an ordered list of sample slots on an admissible aerodynamic branch. Each sample has CL, CD, validity and optional angle of attack and trim metadata. Preserve gaps with `None` or invalid samples. A sweep can also carry a source diagnostic and same-reference level-flight power. |
| `solve_glide_point(sweep, inputs, tolerances)` | Returns a status and reason at the requested speed, plus available kinematics and residuals. Records root count, source sample indices, interpolation fraction and method. Successful points contain CL, CD, force components, glide angle, speed components, glide ratio, sink rate and trim status. |
| `evaluate_glide(sweeps, inputs, tolerances)` | Sorts unique requested airspeeds and retains every result, including unavailable points. Reports best sampled glide ratio and minimum sampled sink with speed, ties and coverage. |
| `evaluate_aircraft_glide(configuration, aircraft, rho_kg_m3=..., g_mps2=...)` | Adapts the existing `AircraftEvaluation` to two glide evaluations. Uses the wing and estimated-aircraft coefficients already present in each flight sweep. |

A future provider can supply a converged aircraft-trim state as a single
sample or a sequence of adjacent admissible states on a coupled branch.
The solver uses the ordering and coefficients. It requires no global
parameter and no angle of attack. An exact-sample solution retains the
provider's trim status. A glide result interpolated between any
trim-assessed samples records `interpolated_trim_unverified`. A later
coupled solver must establish trim at that interpolated state separately.

## Run and export

The optional study is off by default. From the repository root, use the
usual XFOIL configuration and run:

```powershell
python main_aerodynamics.py --glide-study --config baseline
```

Edit `velocities_mps` in the desired entry of
[main_aerodynamics.py](../main_aerodynamics.py). An exploratory first grid
is `tuple(range(8, 26))` in m/s. Refine near interior optima and inspect
boundaries and data gaps before drawing conclusions. These velocities are
study settings. They do not establish the flight envelope. Enabling glide
reuses exactly the aerodynamic evaluation speeds.

Use `--save-plots DIRECTORY --no-plot` for the PNG figures and
`glide_results.json`. The latter identifies model
`dbf.steady_glide.translational.v1`, schema version 1. It records
the resolved wing design variables and solver settings, reference-specific
aerodynamic model IDs and resolved inputs, all requested speed results,
residuals and tolerances, limitations, and sampled optima. The same plotting
interface accepts other `GlideEvaluation` providers.

## Numerical method and validity

1. Retain the original sweep order and the increasing-CL attached branch
   identified by `FlightEvaluation.polar`. Keep invalid, nonconverged,
   excluded and missing samples as gaps. A sample with nonfinite CL or CD
   or with nonpositive CD also breaks interpolation. A finite sample with
   nonpositive CL can bound a segment, but only positive lift and drag
   qualify at the solved point.
2. At each speed, linearly interpolate CL and CD between adjacent valid
   slots in a local fraction from 0 to 1. The squared force magnitude is
   quadratic in that fraction. Split at an interior minimum and use
   bisection on each sign-changing portion. Check samples directly and
   recognize a tangent within eight units of roundoff at the weight scale.
   The algorithm does not fill gaps, extrapolate or fit a global polar.
3. Keep only a unique physical equilibrium. Multiple roots, a constant
   equilibrated segment, absent data, or failure to meet equilibrium are
   reported without choosing an operating point. The force tolerance is
   `max(1e-8 N, 1e-10 W)`. The default bisection fraction tolerance is
   `1e-12`. The sink identity tolerance is `V * force_tolerance / W`.
4. Compute the optima from valid speed points. A bracketed optimum has
   valid immediate neighbors on both sides. A point at the first or last
   requested speed is an evaluated-grid boundary. An interior point next
   to an unavailable point is flagged separately. Exact ties retain all
   tied speeds and mark the lowest speed. Curves break at unavailable speeds.

## Sources and input provenance

| ID | Source and application |
|---|---|
| G01 | [NASA Glenn, Vector Balance of Forces — Glider](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/vector-balance-of-forces-glider/). Steady force balance, geometry and glide ratio. |
| G02 | [Harry Smith, Aircraft Flight Mechanics, Gliding Flight](https://www.aircraftflightmechanics.com/AircraftPerformance/GlidingFlight.html#gliding-flight-unpowered-descent). Force components along and normal to the flight path, and the difference between level-flight and exact glide lift. |
| G03 | [Aircraft evaluation](aircraft_analysis.py) and [engineering settings](../main_aerodynamics.py). Configuration-specific speed, assumed mass, LLT reference area and aerodynamic samples. |
| G04 | [Atmosphere and gravity](../initializations.py). Standalone defaults of 1.225 kg/m³ and 9.81 m/s². |

| Input | Origin and status |
|---|---|
| Mass and speeds | Resolved configuration inputs, with mass interpreted as total aircraft mass for both references. The validation grid uses a 2.2 kg assumed baseline over 8–25 m/s in 1 m/s increments. |
| Reference area and coefficients | G03 at each requested speed, with its native reference area and existing convergence flags. Reynolds dependence comes from each speed-specific sweep. |
| Additional equivalent drag area | The isolated wing uses zero. Estimated-aircraft CD uses the resolved G03 area already applied in the sweep. The baseline uses 0 m² for both, so its two reference curves coincide. |
| Level-flight power | Existing estimated-aircraft aerodynamic power. The isolated-wing comparison uses its stored wing CD at the level-flight operating point. |

## Numerical validation

The 20 m/s baseline wing sweep reproduced 41 of 43 valid samples, sampled
(C_{L,max}=1.2466) at 15.5°, and peak wing (L/D=31.98). That last
number is a maximum across the angle sweep. The glide result at a specified
speed uses only its equilibrium operating point.

| Study grid and reference | Best sampled glide ratio | Minimum sampled downward sink |
|---|---:|---:|
| Baseline, configured 8, 12, 20 m/s, both references | 26.3568 at 20 m/s, grid boundary | 0.46629 m/s at 12 m/s, adjacent point unavailable |
| Baseline, exploratory 8–25 m/s in 1 m/s increments, both references | 29.4373 at 15 m/s, bracketed | 0.46629 m/s at 12 m/s, bracketed |
| Custom design, configured 8–24 m/s in 4 m/s increments, isolated wing | 26.7074 at 16 m/s, bracketed | 0.47958 m/s at 12 m/s, adjacent point unavailable |
| Custom design, same grid, estimated aircraft | 10.4565 at 12 m/s, adjacent point unavailable | 1.14240 m/s at 12 m/s, adjacent point unavailable |

The baseline uses 2.2 kg and zero extra drag area. The custom design uses
1.9464 kg for both references and 0.012 m² additional area for the estimated
aircraft. The two coarse grids include an 8 m/s point with no physical
equilibrium on the supported branch. On the exploratory baseline grid, the
solver retained five unavailable points at 8, 9, 10, 19 and 21 m/s, with
no supported equilibrium at those speeds. At 19 and 21 m/s the valid branch
started at CL 0.4467 and 0.3099, above even the corresponding level-flight
lift coefficients of 0.3388 and 0.2774. Across valid baseline points the
maximum resultant-force residual was about (2.3 	imes 10^{-12}) N, and
the largest paired difference between exact sink and level-flight
power divided by weight was 0.00315 m/s.

[Glide tests](../tests/test_glide_analysis.py) check the exact force and
sink identities, a parabolic polar used only as a test fixture, ambiguous
roots, unavailable samples, and plot and JSON export contracts.

## Limitations and refinement

- The estimated-aircraft model leaves V-tail lift and drag, trim-induced
  main-wing loading and wing-tail interaction unresolved.
- Fuselage and boom drag are unresolved as separate contributions.
  Stationary and windmilling propeller drag are unresolved. The additional
  area may implicitly represent some of these terms. When adding explicit
  components, remove their contribution from the equivalent drag area
  to avoid counting it twice.
- The model assumes still air, steady straight flight and zero thrust.
  Actual trim and control authority remain unevaluated.
- The current source uses attached-branch numerical data. The speed and
  angle grids, aerodynamic model validity, and any missing samples limit
  the sampled results. A measured flight polar or suitable higher-fidelity
  aerodynamic and trim model is needed for validation on the aircraft.
