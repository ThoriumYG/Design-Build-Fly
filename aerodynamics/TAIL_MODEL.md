# Preliminary V-tail sizing

Step 4A establishes a PDR envelope for a symmetric, fixed, passive V-tail with
two panels and no control surfaces. The main-wing halves rotate independently
about the spar. Symmetric rotation commands pitch and differential rotation
commands roll. For a longitudinal static-stability perturbation, both wing
incidences are held fixed. The equilibrium calculation gives a tail-force
demand. Actual trim, directional stability, and the overall area requirement
remain open.

## Coordinates and units

- All longitudinal positions are in metres, positive aft, from the **same
  named datum** within a case. Lift is positive upwards and pitching moment
  is positive nose-up. The fixture datum is the analytical wing MAC leading
  edge. Its relation to the root leading edge and the spar remains unresolved.
- The AC-to-AC arm is `l_t = x_tail_ac - x_wing_ac` and must be positive.
  The signed arm for the tail moment about the CG is
  `l_t_CG = x_tail_ac - x_cg`. Moving the CG changes the second arm.
- `S_t` is the sum of the two physical panel planform areas in m². Dihedral
  `Gamma` is measured from horizontal in radians. All aerodynamic slopes
  use rad⁻¹. Static margin and the downwash gradient are ratios. Moments are
  in N·m.

### Repository datum and moment checks

| Repository location | Current convention and integration consequence |
|---|---|
| [initializations.py](../initializations.py) | The header places component positions at the wing spar/joiner datum with negative forward. Its variable glossary defines `x_CG` and `x_NP` from the wing root leading edge. Establish the transform and verify component positions before using a mass table. |
| [structures.py](../structure/structures.py) and [aerodynamics.py](aerodynamics.py) | `CG_position` and `NP_position` document the root leading edge. The neutral-point helpers also specify that origin. The public CG and NP functions are placeholders. |
| [aircraft.scad](../openSCAD_Plane/aircraft.scad), [tailplane.scad](../openSCAD_Plane/tailplane.scad) and [repo_bridge.py](../openSCAD_Plane/live/repo_bridge.py) | CAD annotates CG and NP relative to the wing leading edge in mm and offsets their display from the spar by the root-chord spar fraction. The tail has its own positioning and local spar/incidence transforms. The bridge multiplies Python CG and NP by 1000 and supplies no datum conversion. A tail placement parameter or a leading-edge position needs a geometry and datum check before it can establish a tail AC. |
| [lifting_line.py](lifting_line.py) and [aircraft_analysis.py](aircraft_analysis.py) | LLT reports an integrated section moment coefficient, normalized by lifting-line area and MAC. The coordinator exposes it as `wing_cm` or sweep `Cm`. The current pipeline supplies neither a verified whole-wing AC position nor a moment transfer to that AC. |

No automatic datum conversion is applied. In particular, quarter MAC,
quarter root chord, and the spar/joiner are separate references until a
geometry reconciliation establishes their relationships.

## Model equations

### Force and moment equilibrium

Resolve vertical forces and pitching moments about the CG. For a force
acting upward aft of the CG, the pitching moment is nose-down.

```text
q = 0.5 rho v²                     W = m g
M_ac = q S_w MAC Cm_ac
L_w + L_t = W
0 = M_ac - L_w (x_wing_ac - x_cg) - L_t (x_tail_ac - x_cg)
```

Substituting `L_w = W - L_t` gives the Step 4A equilibrium expressions.
T01 provides the moment and lift framework. The substitution and signed
tail-force expression below are project algebra.

```text
L_t = [M_ac + W (x_cg - x_wing_ac)] / l_t
L_w = W - L_t
M_tail_cg = -L_t l_t_CG
```

The inputs describe steady level flight. The model omits fuselage and
propulsion pitch moments, drag moment arms, and intrinsic tail pitching
moment. A negative `L_t` represents downforce, with corresponding increased
wing lift demand.

### Downwash and longitudinal stability

T01 applies elliptical loading to obtain
`epsilon_alpha = 2 a_w / (pi AR_w)`. This approximates the wing-induced
downwash gradient. The actual tail samples a wake with chordwise, spanwise
and vertical gradients. Its location, wing loading, wake development, and
propeller slipstream need separate treatment. The estimator exposes an
out-of-domain result as a `ValueError`.

The T03 longitudinal formulation uses a `cos²(Gamma)` effectiveness factor.
One cosine resolves the change in incident flow onto each panel's normal
direction and the other resolves its normal-force change vertically. With
tail/freestream dynamic-pressure ratio `eta_t` and fixed wing incidence,
the effective tail slope per unit normalized physical area is
`k_t = eta_t a_t cos²(Gamma) (1 - epsilon_alpha)`.

With constant intrinsic moments over the perturbation, the lift slope of
the aircraft is the sum of the wing and effective tail slopes, referenced
to wing area. Setting the derivative of moment about the neutral point to
zero gives the lift-slope-weighted aerodynamic centre. The following
inversion for physical area, retaining tail lift slope in the denominator
of the neutral-point expression, is project algebra based on that model.

```text
x_np_required = x_cg + SM_min MAC
delta_x = x_np_required - x_wing_ac
a_aircraft = a_w + k_t S_t / S_w
x_np = (a_w x_wing_ac + (k_t S_t / S_w) x_tail_ac) / a_aircraft

S_t_long = S_w a_w delta_x / [k_t (l_t - delta_x)]
SM_achieved = (x_np - x_cg) / MAC
```

A target at or forward of the wing AC needs zero longitudinal area. A
positive shift requires a tail with positive longitudinal effectiveness
and a target strictly forward of its AC. With positive effectiveness, the
tail AC is an asymptote. The code substitutes the computed area back into
the lift-slope and neutral-point equations to report the achieved margin.
Zero longitudinal area can coexist with a nonzero equilibrium tail force.

### Equivalent areas and volumes

T03 §2.2.2 gives the cosine-squared and sine-squared equivalents. These
represent aerodynamic effectiveness. Simple geometric projections would
use a single sine or cosine. The Step 4A volume normalization deliberately
uses the AC-to-AC arm in both directions. Other conventions use a CG-to-tail
arm, so compare volume coefficients only after checking their definitions.

```text
S_h = S_t cos²(Gamma)                  S_v = S_t sin²(Gamma)
V_h = S_h l_t / (S_w MAC)             V_v = S_v l_t / (S_w b_w)
physical area ratio = S_t / S_w
```

`S_v` and `V_v` alone give no directional stability requirement. T03's
directional formulation includes further factors outside Step 4A.

## Python interface

Import from `aerodynamics.tail_sizing`. This module uses the standard
library and explicit numerical inputs. There are no production geometry,
atmosphere, mass, or aerodynamic defaults.

| Interface | Contract |
|---|---|
| `TailSizingCase(...)` | Frozen keyword-only input record. Supply all numerical fields in the input register, a nonempty common `datum`, and a case `name`. Every numerical field needs an `InputReference(field_name, reference_ids)` entry. Unknown or repeated field entries and missing, blank or repeated IDs within a field raise `ValueError` on construction. A source may be cited by several fields. An ID provides a trace to a source. Source verification and datum conversion are separate engineering tasks. |
| `required_tail_force(case)` | Returns `RequiredTailForce` with signed vertical tail force, required wing lift, signed tail pitching moment about CG, and both arms. Requires positive finite mass, velocity, density, gravity, area and MAC, finite positions and moment coefficient, and a positive AC-to-AC arm. |
| `estimate_downwash_gradient(wing_lift_curve_slope_per_rad, wing_aspect_ratio)` | Requires positive finite inputs. Returns the ratio in [0, 1] or raises `ValueError` with the calculated value when it exceeds 1. |
| `size_tail_for_longitudinal_stability(case)` | Returns `LongitudinalSizing` with minimum physical area, required and achieved NP, achieved margin and aircraft lift slope. Requires positive finite wing area, MAC and both slopes, positive finite pressure ratio, finite positions, positive AC-to-AC arm, finite nonnegative target margin, dihedral in [0, π/2], and downwash gradient in [0, 1]. Status is `sized`, `zero_area` or `unattainable`. The latter retains the required NP and reason, with achieved quantities and minimum area set to `None`. |
| `equivalent_tail_quantities(case, physical_area_m2)` | Returns `EquivalentTail` with physical and both equivalent areas, area ratio and both volumes. Requires nonnegative finite physical area, positive finite wing area, span and MAC, valid dihedral, and a positive AC-to-AC arm. |
| `evaluate_sizing_case(case)` | Returns `TailSizingResult` with the original case, force, longitudinal and equivalent results, limitations, and issues. Equivalent quantities use the calculated longitudinal area. Invalid numerical inputs in pure calculations raise `ValueError`. The case evaluator captures those failures, retains independent results, and reports `invalid_input`. For valid inputs it reports `calculated` or `unattainable`. |
| `evaluate_sizing_envelope(cases, nominal_case_name=...)` | Takes explicit cases with unique nonempty names and a named nominal case. Retains input order, nominal result, signed force extrema, maximum absolute force and governing case, range and maximum of calculated longitudinal minima and governing case, and cases with issues. Includes results from partially valid cases in each independent metric. Empty metrics are `None`, and first input order breaks ties. The range is a range of **minimum requirements**. It sets no allowable upper or lower design envelope. |

`minimum_directional_area_m2`, `minimum_trim_force_area_m2` and
`governing_minimum_area_m2` remain `None` on every result. The envelope
lists these three unevaluated requirements.

### Standalone integration

Run `python main_aerodynamics.py --tail-study` with the usual XFOIL
configuration. Use `--config` to select aircraft and `--no-tail-study` to
override an enabled default. The tail study is off by default. Edit
`TAIL_STUDY_SETTINGS` and `TAIL_STUDY_OVERRIDES` in
[main_aerodynamics.py](../main_aerodynamics.py). The sizing speed must
appear in that configuration's `velocities_mps`.

| Editable input | Nominal | Exploratory range |
|---|---:|---:|
| CG [% MAC] | 25 | 20–30 |
| Wing AC [% MAC] | 25 | Fixed initially |
| Wing AC to tail AC [m] | 0.72 | 0.60–0.85 |
| V-tail dihedral from horizontal [deg] | 44 | 20–55 |
| Tail normal-force slope [rad⁻¹] | 4.0 | 3.0–5.0 |
| Tail dynamic-pressure ratio | 0.90 | Fixed initially |
| Assumed wing moment coefficient about AC | −0.05 | Fixed initially |
| Minimum static margin | `initializations.SM_min` | Fixed initially |
| Sizing speed | `initializations.v_recon` | Editable |

These settings are exploratory assumptions. Each independent sensitivity
uses nine evenly spaced points between the editable endpoints by default and
includes the nominal point. If a configuration override puts the nominal
point outside an interval, the envelope still includes it and the plot shows
it as an isolated marker. Each case changes one input. The four envelopes
give no combined worst-case estimate or allowable design limits.

`evaluate_tail_study(configuration, aircraft, settings)` in
[tail_sizing_analysis.py](tail_sizing_analysis.py) returns a
`TailStudyResult`. It retains the resolved settings, sourced wing inputs,
fit diagnostics, the nominal result, and every sensitivity case in input-value
order. The coordinator uses `AircraftEvaluation.mass_kg` and
`WingGeometry.reference_area_m2`, `span_m`, `mac_m`, and `aspect_ratio`.
It uses the exact sizing-speed flight key. Missing or unusable sweeps leave
the configuration's sizing unavailable and retain the reason.

The lift-curve fit is ordinary least squares of `CL` against radians, with
an intercept. It uses finite, valid and converged samples in the inclusive
−2° to +6° window used by the baseline report. The initial screening criteria
are at least five distinct angles, at least 4° between the first and last
valid sample, positive slope, and (R^2 ge 0.98). These are project
numerical checks on sampling and linearity. They do not establish physical
linearity or prediction uncertainty. The report retains the actual interval,
sample count, slope and (R^2), including failed fits when estimable. The
downwash estimator uses the accepted slope and the configuration's aspect
ratio. A rejected fit or invalid downwash leaves the case unevaluated.

The coordinator converts percentages to distances using the LLT MAC and
converts dihedral to radians. It retains the explicit `wing_cm_ac` assumption.
The wing-only level-flight point uses lift equal to weight. Tail equilibrium
changes that lift demand, so the two results are reported separately.

#### Wing lift feasibility

For each equilibrium result, the coordinator calculates
`required_cl = required_wing_lift_n / (0.5 rho v² S_w)`. It compares
the demand with the inclusive minimum and maximum of the finite, valid,
converged wing samples across the full sweep at the selected sizing speed.
The lift-curve fit window and the sampled lift range serve different purposes.
The check uses bounds and does not resolve gaps between valid samples.

The check reports `within_sampled_range`, `below_sampled_range`, or
`above_sampled_range`. Missing sweep data or a sweep with no usable samples
gives `aerodynamic_data_unavailable`. If a sampled range exists and force
equilibrium is unavailable, the status is `required_wing_lift_unavailable`.
The required coefficient is retained when it can be calculated. Sizing and
its extrema retain results outside the sampled wing range. Meeting the
sampled bounds alone provides no verification of achievable fixed-tail trim.

The configuration stores `sampled_wing_cl_range` and `nominal_wing_lift`.
Each sensitivity stores `wing_lift_checks` keyed by the corresponding case
name in its envelope.

#### Provenance overrides

Use the `provenance_overrides` mapping on `TailStudySettings`, or in one
entry of `TAIL_STUDY_OVERRIDES`. Keys match editable engineering input
names. A `_range` key documents the sensitivity interval independently of
the nominal input. For example, a replacement arm can be configured with
the following entry:

```python
"shorter-wing": {
    "tail_arm_m": 0.70,
    "provenance_overrides": {
        "tail_arm_m": TailAssumptionSource(
            "LAYOUT-02", "Preliminary layout, drawing 02",
            "Candidate AC spacing for the shorter-wing study",
        ),
    },
},
```

Default references apply where no override is supplied. For the overridden
field, the case cites `override:<field>:<reference_id>` and the export retains
the source and justification. References for unchanged dependencies remain
in place. In this example, the derived tail AC still cites its wing AC
source. Sensitivity points use the range source or the default exploratory
grid reference B04. The nominal point retains its own reference.

Use `--save-plots DIRECTORY --no-plot` for PNGs and
`tail_sizing_cases.json`. Schema version 2 identifies the model as
`dbf.preliminary_v_tail.longitudinal.v1`. The export includes the resolved
wing input variables passed to the geometry layer, configuration and sizing
velocity, source IDs, fit samples and criteria, full case data, lift checks,
and extrema. Run-level solver settings record the wing and LLT panel counts,
Reynolds sampling and floor, sweep angles, XFOIL operating and paneling
settings, worker count, executable setting, and cache path. Paths and numeric
settings are represented using JSON strings, numbers, arrays, or null.
`--no-tail-study` preserves wing-only output and export. A 20% physical-area
cap is neither applied nor plotted.

## Source register

| ID | Source and checked scope |
|---|---|
| T01 | [MIT 16.333, Aircraft Stability and Control, Lecture 2, Fall 2004](https://ocw.mit.edu/courses/16-333-aircraft-stability-and-control-fall-2004/resources/lecture_2/), printed slides 2–3 through 2–9. Reviewed wing pitching moment, tail lift and dynamic-pressure ratio, elliptical downwash on slide 2–5, combined slope and stick-fixed neutral point. The 0.90 fixture ratio is a project assumption informed by the lecture's discussion of location-dependent values. |
| T02 | [Purser and Campbell, NACA Report 823, 1945](https://ntrs.nasa.gov/citations/19930091901). Checked the [report summary](https://ntrs.nasa.gov/api/citations/19930091901/downloads/19930091901.pdf#page=1) for the scope of the isolated-tail tests and complete-model analysis. It provides historical experimental context for V-tail effectiveness. Its results do not validate this aircraft. The numerical projection equations used here were checked directly in T03. |
| T03 | [Nikolaou et al., Aerospace 13(7), 658, 2026](https://www.mdpi.com/2226-4310/13/7/658), [DOI](https://doi.org/10.3390/aerospace13070658). Reviewed §2.2.1 equations (1), (3), and (5) for longitudinal effectiveness, sideforce context and pitch derivative, and §2.2.2 for equivalent areas. The paper's comparisons with CFD are numerical verification for its reference configuration. |
| P01 | Step 4A PDR task brief, aircraft concept, equation set, explicit fixture and expected values. Project-provided inputs tagged as assumptions remain provisional. |
| P02 | Step 1 and Step 3 baseline run records at 20 m/s on `aero_pdr_development`. XFOIL 6.99 and nonlinear LLT, with valid-sweep baseline area and reported linear-window slope. No experimental validation. See [baseline report method](aerodynamics.py) and [standalone study](../main_aerodynamics.py). |
| P03 | [BASELINE_DESIGN](../analysis_and_optimization/baseline_design.py), [initializations.py](../initializations.py), [Structures placeholder](../structure/structures.py) and [baseline study inputs](../main_aerodynamics.py). Repository sources for declared constants and settings. |
| P04 | [Checked-in aircraft CAD](../openSCAD_Plane/aircraft.scad), [default settings](../openSCAD_Plane/default_values.scad), [live snapshot](../openSCAD_Plane/live/live_params.scad) and [2026-12-01 archived CAD](../openSCAD_Plane/OpenSCAD%20Model-20261201.zip). Inspected settings show `HTP_dihedral = 20` degrees and `HTP_x_position = 750` mm. The origin of the fixture's 44° and 747 mm CAD values could not be reproduced from these settings. |
| P05 | RFP V1 (28.10.2026), as cited in [initializations.py](../initializations.py). Original rules verification is pending. The repository declarations alone cannot establish the applicable V-tail area restriction. |
| P06 | User-supplied OpenSCAD screenshot dated December 5, 2026, CAD revision unknown. The Step 4B brief identifies the displayed settings as 44° dihedral and 747 mm placement. The image is not in this checkout, so this register records the user-supplied description. These values motivate the preliminary settings and do not resolve the discrepancy with P04 or establish the tail AC. |
| B01 | Calculated wing inputs from the named `AircraftEvaluation` and selected speed. The export retains unrounded LLT area, span, MAC, AR, and the assumed configuration mass. |
| B02 | Speed-specific ordinary least-squares fit to the valid converged LLT sweep. The export records the configuration, velocity, fitted data points, numerical criteria and diagnostics. |
| B03 | Step 4B engineering settings resolved in [main_aerodynamics.py](../main_aerodynamics.py), including per-configuration overrides and independent range definitions. These are exploratory project assumptions. |
| B04 | Step 4B exploratory one-parameter grid in the resolved engineering settings. Individual range sources can be recorded separately from nominal-value sources. |

## Input and assumption register

The values below define the analytical fixture only. Classifications refer
to each input's origin. Calculated quantities need independent engineering
validation before they become design evidence.

| ID / case field | Fixture value and unit | Classification | Exact origin and physical justification | Validation status and required refinement |
|---|---|---|---|---|
| I01 `wing_area_m2` | 0.2881 m² | Calculated quantity | P02 rounded baseline LLT reference area, consistent with the coefficient normalization | Reproduced numerically in Step 3. Use unrounded `reference_area_m2` per configuration. |
| I02 `wing_span_m` | 2.0 m | Design variable | P03 `BASELINE_DESIGN["wing_span"]`, tip-to-tip span for AR and vertical volume | Checked against the baseline dictionary. Verify against the selected design and as-built span. |
| I03 `mac_m` | 0.1584 m | Calculated quantity | P01 previous preliminary MAC estimate, used as the moment length scale. The Step 1 demo printed the geometric `Wing.cmac` near this value. | Fixture only. Step 3 printed LLT MAC 0.1583 m. Verify and use `AeroModel.mac` for consistent normalization in integration. |
| I04 `wing_lift_curve_slope_per_rad` | 5.899 rad⁻¹ | Calculated quantity | P02 Step 1 baseline wing slope at 20 m/s from samples in the demo's −2° to 6° fit window | Numerically reproduced in the baseline study. Refit for each configuration, speed and valid linear regime. |
| I05 `x_wing_ac_m` | 0.0396 m, 25% MAC | Engineering assumption | P01 quarter-chord approximation about the I18 datum, with T01 as theoretical context | Unverified wing AC. Determine finite-wing AC and transfer the moments from a common reference. |
| I06 `x_cg_m` | 0.03168 / 0.03960 / 0.04752 m, 20/25/30% MAC | Engineering assumption | P01 exploratory range, relative to I18, to exercise aft-CG stability and forward-CG force demand | No as-built CG evidence. Calculate and measure the actual loaded envelope. |
| I07 `x_tail_ac_m` | 0.7596 m, using `l_t = 0.72 m` | Engineering assumption | P01 SCAD-informed arm motivated by the 747 mm position in P06. The model adds the assumed arm to I05. The placement alone does not establish the aerodynamic centre. | P04 differs from P06. Identify the CAD revision and convert the actual wing and tail AC coordinates to a common datum. |
| I08 `wing_cm_ac` | −0.05, dimensionless | Engineering assumption | P01 illustrative nose-down moment about I05 to exercise tail downforce | Unverified and independent of LLT moment output. Obtain a wing moment about a verified AC under the relevant flight conditions. |
| I09 `mass_kg` | 2.2 kg | Engineering assumption | P03 `structures.aircraft_mass` placeholder and standalone `baseline` assumed mass, used only as an explicit weight input | No verified mass buildup. Measure and calculate by configuration, including tail mass. |
| I10 `tail_dihedral_rad` | 0.767945 rad (44°) | Design variable | P01 and P06 supplied screenshot setting for resolving symmetric panel forces | P04 differs from P06. Identify the CAD revision and check the angle on the candidate airframe. |
| I11 `tail_normal_force_slope_per_rad` | 4.0 rad⁻¹ | Engineering assumption | P01 illustrative finite-wing normal-force slope before the V-tail projection | Unverified. Calculate and test appropriate tails across chord, Reynolds number, incidence, aspect ratio and interference conditions. |
| I12 `tail_dynamic_pressure_ratio` | 0.90, dimensionless | Engineering assumption | P01 selected ratio `q_t/q`, literature-informed by T01 slide 2–5 for a location-dependent local pressure correction | Literature-informed only, with no measured project value. Estimate or measure local flow in the wake and slipstream. |
| I13 `downwash_gradient` | 0.270484, rad/rad | Calculated quantity | T01 elliptical-loading expression applied to I04 and `AR_w = I02²/I01 ≈ 13.8841` | Formula checked analytically. Compute the gradient at the actual tail across the operating envelope. |
| I14 `minimum_static_margin` | 0.18, dimensionless | Requirement | P03 `initializations.SM_min`, attributed to P05 and used as a PDR target | Verify the original RFP wording, conditions and margin definition. |
| I15 `velocity_mps` | 20 m/s | Requirement | P03 `initializations.v_recon`, the designated reconnaissance speed used for the baseline | Repository value checked. Verify RFP and expand the actual operating-speed envelope. |
| I16 `rho_kg_m3` | 1.225 kg/m³ | Literature-based quantity | P03 `initializations.rho`, repository ISA sea-level density for freestream dynamic pressure | Standard-atmosphere assumption. Use mission/test density for case-specific sizing. |
| I17 `g_mps2` | 9.81 m/s² | Literature-based quantity | P03 `initializations.g`, rounded standard gravity for mass-to-weight conversion | Rounded project constant. Use the same convention as the mission analysis. |
| I18 `datum` | Analytical wing MAC leading edge, x = 0 m | Engineering assumption | Project fixture convention defines the origin for the percentages in P01 | Algebraic datum only. Relate to the actual MAC leading edge, wing root leading edge and joiner. |
| I19 `name` and nominal selection | `20% MAC`, `25% MAC` (nominal), `30% MAC` | Engineering assumption | P01 CG study with central input selected as nominal for reporting | Reporting convention. Use a documented nominal loaded aircraft case after CG validation. |

| ID | Model assumption or restriction | Origin, justification and verification status |
|---|---|---|
| A01 | Steady level force balance and constant intrinsic wing moment over a stability perturbation | P01 and T01 small-perturbation framework. It isolates the lift and pitch balance. Verify asymmetric actuation and nonlinear effects in later trim and dynamics work. |
| A02 | Fuselage and propulsion moments, drag arms and intrinsic tail moment are omitted | P01 scope reduction for an analytical estimate. Their size is unverified. Quantify them at representative speeds, incidence and thrust settings. |
| A03 | Fixed wing incidence and linear symmetric tail effectiveness | P01 control concept and T03 equations (1) and (5). This enables a derivative at a held actuator command. Verify aeroelastic and actuator effects, local flow, and tail-panel interference. |
| A04 | AC-to-AC volume arm in both directions | P01 reporting convention. It makes both coefficients independent of CG movement. Check reference definitions before comparing to other tail volume data. |
| A05 | The repository's 0.20 area ratio is unenforced | P03 `tail_area_ratio_max` describes a "normal" tail, with applicability to both physical V-tail panels unresolved. Verify P05 before introducing any design cap. |

## Numerical validation

At 20 m/s, `q = 245 Pa`, weight is 21.582 N, and
`k_t = 1.358956 rad⁻¹`. Forces and moments below follow the sign conventions
above. Every sized case reaches a static margin of 0.18.

| CG / MAC | Tail force [N] | Wing lift [N] | Tail moment about CG [N·m] | Longitudinal minimum [m²] | Achieved NP [m] |
|---:|---:|---:|---:|---:|---:|
| 20% | −1.01383 | 22.59583 | +0.73799 | 0.036820 | 0.060192 |
| 25% | −0.77643 | 22.35843 | +0.55903 | 0.051566 | 0.068112 |
| 30% | −0.53903 | 22.12103 | +0.38383 | 0.066653 | 0.076032 |

The nominal minimum has `S_h = 0.026683 m²`, `S_v = 0.024883 m²`,
`S_t/S_w = 0.178985`, `V_h = 0.420980`, and `V_v = 0.031093`.
The 20% MAC case governs absolute force and the 30% MAC case governs
longitudinal area. [Analytical tests](../tests/test_tail_sizing.py) also
reconstruct moments about the CG and verify the margin from
`-C_m_alpha / C_L_alpha`, equivalent areas, sensitivity, datum translation,
zero-area and unreachable cases, and invalid input handling.

### Integrated baseline at 20 m/s

Fresh XFOIL polars reproduced the baseline wing sweep with 41 of 43 valid
samples, sampled (C_{L,max}=1.2466) at 15.5°, and peak wing (L/D=31.98).
The fit used all 17 samples from −2° through +6°, giving
(a_w=5.89921156 mathrm{rad}^{-1}), (R^2=0.99654), and
(epsilon_alpha=0.270455). The wing reference area is 0.288058514 m²,
the LLT MAC is 0.158319594 m, and the LLT aspect ratio is 13.8860676.

| CG / MAC | Integrated tail force [N] | Integrated longitudinal minimum [m²] | Step 4A minimum [m²] |
|---:|---:|---:|---:|
| 20% | −1.013205 | 0.03679534 | 0.03682003 |
| 25% | −0.775924 | 0.05153061 | 0.05156550 |
| 30% | −0.538642 | 0.06660715 | 0.06665266 |

Using the unrounded area and LLT MAC changes the assumed absolute AC and
CG positions, pitching moment and required neutral-point shift. The
unrounded slope and aspect ratio also change tail effectiveness through
downwash. The nominal force changes by +0.000506 N and the nominal area by
−0.00003489 m². Step 4A equations and the assumed `Cm_ac` are unchanged.
The integrated nominal case has 22.35792 N wing lift, +0.55867 N·m tail
moment about CG, 0.02666450 m² horizontal equivalent area, 0.02486611 m²
vertical equivalent area, (S_t/S_w = 0.17889), (V_h = 0.42097),
(V_v = 0.03108) and achieved static margin 0.18.

The largest absolute force in the CG sensitivity is 1.013205 N at 20% MAC.
The largest longitudinal minimum in that sensitivity is 0.06660715 m² at
30% MAC. The independent arm, dihedral and tail-slope area ranges are
0.043376–0.062351 m², 0.030197–0.081050 m² and 0.041224–0.068707 m²,
respectively. These studies hold the other parameters at nominal values.
The 1.8 m example wing also completed the integrated comparison, with a
nominal longitudinal minimum of 0.04748196 m² and tail force of −0.698331 N.

[Integration tests](../tests/test_tail_sizing_analysis.py) check mapping and
fit units, rejected inputs and incomplete data, provenance, independent
trends, configuration overrides, plot and JSON export, and wing-only mode.

## Limitations and refinement plan

1. Establish the common datum, actual CG envelope and configuration-dependent
   mass. Confirm as-designed and as-built locations. Establish the main-wing
   AC and its pitching-moment reference at representative incidence and speed.
2. Refine tail normal-force derivatives and force limits with representative
   Reynolds numbers, local downwash and propeller slipstream. Include V-tail
   panel and fuselage interference and verify with suitable higher-fidelity
   analysis or measurements.
3. Add fuselage pitching and directional stability contributions and derive
   applicable directional requirements. Evaluate tail force limits, available
   wing-incidence range, and actual trim with the fixed tail.
4. Include tail drag, mass and aeroelasticity in configuration trade studies.
   Evaluate dynamic stability and pitch, roll, and yaw control authority.
5. Check the original RFP for the static-margin requirement and the tail-area
   definition and restriction. `initializations.tail_area_ratio_max = 0.20`
   is annotated for a "normal" tail. Step 4A applies no physical V-tail area
   cap. The aft-CG fixture result is about 23.1% of wing area and says nothing
   about RFP compliance.
