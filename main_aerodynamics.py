"""Compare preliminary aerodynamic configurations. Run python main_aerodynamics.py."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict, replace
from itertools import cycle
from pathlib import Path

import numpy as np
import pandas as pd

import initializations as init
from aerodynamics.aerodynamics import WING_KEYS, wing_kwargs
from aerodynamics.aircraft_analysis import AircraftEvaluation, evaluate_aircraft
from aerodynamics.glide_analysis import MODEL_ID as GLIDE_MODEL_ID
from aerodynamics.glide_analysis import evaluate_aircraft_glide
from aerodynamics.tail_sizing_analysis import (
    SENSITIVITIES,
    TailAssumptionSource,
    TailStudySettings,
    evaluate_tail_study,
)
from analysis_and_optimization.baseline_design import AERO_SETTINGS, BASELINE_DESIGN


# Study inputs. Copy a configuration to add another. Names are used in reports
# and can be selected with --config. Wing twist is in degrees, spar position in
# percent chord, and the NACA code is text (keep any leading zeros).
CONFIGURATIONS = {
    "baseline": {
        "design_variables": {**BASELINE_DESIGN},
        "mass_kg": 2.2,
        "additional_drag_area_m2": 0.0,  # Zero for comparison with the wing-only demo.
        "velocities_mps": (8.0, 12.0, 20.0),
    },
    "custom-design": {
    "design_variables": {
        # --- Flight parameters ---
        "cruise_speed": np.arange(11, 26),  # [m/s]
        "max_velocity": 25.0,              # [m/s]

        # --- Wing geometry ---
        "wing_root_chord": 0.2125,           # [m]
        "wing_span": 2.0,                  # [m]
        "wing_taper_ratio": 0.175,           # [-]
        "wing_ellipticity": 1.5,           # 1 = straight, 2 = elliptical
        "wing_tip_twist": -3.0,            # [deg], negative = washout
        "wing_spar_position": 25.0,        # [% chord]
        "wing_NACA": "4408",               # NACA airfoil designation

        # --- Propulsion ---
        "battery": "3S_2200_20C",
        "motor": "A30-22S",
        "propeller": "APC_9x6",
    },

    # --- Aircraft assumptions ---
    "mass_kg": 1.9464,                        # Total aircraft mass [kg]
    "additional_drag_area_m2": 0.012,      # Non-wing equivalent drag area [m^2]

    # --- Aerodynamic evaluation ---
    "velocities_mps": tuple(range(8, 26)),
    },
}

# Set an absolute executable path here or leave None to use AERO_SETTINGS.
# The command-line --xfoil option takes precedence.
XFOIL_EXECUTABLE = None


# Optional glide study. Enable here or pass --glide-study. The study reuses
# each configuration's velocities_mps. For an exploratory glide sweep, set
# that input to tuple(range(8, 26)) and refine around the sampled optima.
GLIDE_STUDY_ENABLED = False


# Optional preliminary V-tail study. Enable here or pass --tail-study.
# Set the sizing speed to one of the configuration's velocities_mps.
# Percent MAC positions are measured from the named analytical datum.
TAIL_STUDY_ENABLED = False
TAIL_STUDY_SETTINGS = TailStudySettings(
    datum="analytical wing MAC leading edge",
    sizing_velocity_mps=init.v_recon,
    cg_percent_mac=25.0,
    wing_ac_percent_mac=25.0,
    tail_arm_m=0.72,  # Wing AC to tail AC [m], provisional.
    tail_dihedral_deg=44.0,  # From horizontal, provisional screenshot setting.
    tail_normal_force_slope_per_rad=4.0,
    tail_dynamic_pressure_ratio=0.90,
    wing_cm_ac=-0.05,  # Assumed about wing AC. Independent of LLT section moments.
    minimum_static_margin=init.SM_min,
    # Exploratory ranges with one varied input at a time.
    cg_percent_mac_range=(20.0, 30.0),
    tail_arm_m_range=(0.60, 0.85),
    tail_dihedral_deg_range=(20.0, 55.0),
    tail_normal_force_slope_per_rad_range=(3.0, 5.0),
    sensitivity_points=9,
)
# Use the same field names as above, keyed by configuration name.
# A provenance entry can identify the source of a nominal value or range.
TAIL_STUDY_OVERRIDES = {
    # "shorter-wing": {
    #     "cg_percent_mac": 27.0,
    #     "provenance_overrides": {
    #         "cg_percent_mac": TailAssumptionSource(
    #             "CG-study-01", "Team mass study", "Loaded aircraft estimate",
    #         ),
    #     },
    # },
}


STALL_METHODS = {
    "interpolated_sampled_lift_limit": (
        "interpolated lift minus weight between speed-specific sampled lift limits"
    ),
    "fixed_cl_at_reference_speed": "held sampled CL_max fixed at the reference speed",
    "sampled_lift_equals_weight": "sampled lift limit equals weight at the reference speed",
    "unavailable": "no usable positive sampled lift limit",
}


def _number(value, digits=4):
    return "-" if value is None else f"{value:.{digits}f}"


def _level_status(flight):
    status = flight.level_flight_status.replace("_", " ")
    return status.replace("cl max", "CL_max").replace("cl range", "CL range")


def report(name: str, study: AircraftEvaluation) -> None:
    """Print geometry, performance metrics and validity for one configuration."""
    g = study.geometry
    print(f"\n{name}")
    print(f"  Wing geometry: span {g.span_m:.3f} m, area {g.reference_area_m2:.4f} m^2, "
          f"aspect ratio {g.aspect_ratio:.2f}, MAC {g.mac_m:.4f} m")
    print(f"  Assumed mass {study.mass_kg:.3f} kg, "
          f"non-wing drag area {study.additional_drag_area_m2:.4f} m^2 "
          f"(additional CD {study.additional_cd:.5f})")
    stall = study.stall
    refs = ", ".join(f"{v:g}" for v in stall.reference_velocities_mps)
    if stall.speed_mps is None:
        print(f"  Estimated wing-based stall speed unavailable ({STALL_METHODS[stall.method]}).")
    else:
        print(f"  Estimated wing-based stall speed {stall.speed_mps:.3f} m/s "
              f"({STALL_METHODS[stall.method]}; reference {refs} m/s).")

    sweep_rows, level_rows, load_rows = [], [], []
    for v, flight in study.flights.items():
        sweep, peak, point = flight.sweep, flight.sampled_peak, flight.level_flight
        positive = None if sweep is None else sweep[sweep.valid & (sweep.CL > 0)]
        best_wing = best_aircraft = None
        if positive is not None and not positive.empty:
            best_wing = positive.wing_lift_to_drag.max()
            best_aircraft = positive.aircraft_lift_to_drag.max()
        sweep_rows.append({
            "V [m/s]": f"{v:g}",
            "Valid sweep": "-" if sweep is None else f"{sweep.valid.sum()}/{len(sweep)}",
            "Sampled CL_max": _number(peak.cl_max if peak else None),
            "Peak alpha [deg]": _number(peak.alpha_deg if peak else None, 2),
            "Best wing L/D": _number(best_wing, 2),
            "Best est. aircraft L/D": _number(best_aircraft, 2),
            "Sampled peak coverage": peak.coverage.replace("_", " ") if peak else "-",
        })
        level_rows.append({
            "V [m/s]": f"{v:g}",
            "CL required": _number(flight.required_cl),
            "Wing alpha [deg]": _number(point.alpha_deg if point else None, 2),
            "Wing Cm": _number(point.wing_cm if point else None),
            "Wing CD": _number(point.wing_cd if point else None, 5),
            "Est. aircraft CD": _number(point.aircraft_cd if point else None, 5),
            "Level-flight status": _level_status(flight),
        })
        load_rows.append({
            "V [m/s]": f"{v:g}",
            "Wing L/D": _number(point.wing_lift_to_drag if point else None, 2),
            "Est. aircraft L/D": _number(point.aircraft_lift_to_drag if point else None, 2),
            "Thrust = drag [N]": _number(point.required_thrust_n if point else None, 3),
            "Aero power [W]": _number(point.aerodynamic_power_w if point else None, 3),
            "Max wing load [N/m]": _number(
                point.spanwise.lift_per_span.max() if point else None, 2,
            ),
        })

    print("\n  Angle sweeps (valid samples only for peak and L/D)")
    print(pd.DataFrame(sweep_rows).to_string(index=False))
    print("\n  Steady level flight")
    print(pd.DataFrame(level_rows).to_string(index=False))
    print("\n  Level-flight performance and loads (estimated aircraft thrust and power)")
    print(pd.DataFrame(load_rows).to_string(index=False))

    print("\n  Diagnostics")
    for v, flight in study.flights.items():
        sweep = flight.sweep
        if sweep is not None:
            valid = sweep[sweep.valid]
            coverage = (
                f"; valid alpha {valid.alpha_deg.min():g} to {valid.alpha_deg.max():g} deg"
                if not valid.empty else ""
            )
            print(f"    {v:g} m/s: {sweep.converged.sum()}/{len(sweep)} converged{coverage}")
            for row in sweep.loc[~sweep.valid].itertuples():
                for message in row.warnings:
                    print(f"      alpha {row.alpha_deg:g} deg: {message}")
        for message in flight.diagnostics:
            print(f"    {v:g} m/s: {message}")


def _label(axis, x_label, y_label, title=None):
    axis.set(xlabel=x_label, ylabel=y_label)
    if title:
        axis.set_title(title)
    axis.grid(alpha=0.25)
    axis.set_axisbelow(True)


def _mark_unavailable(axis, x, color, height):
    """Show an unavailable sample at its x coordinate, outside the data scale."""
    axis.plot(x, [height] * len(x), "x", color=color, transform=axis.get_xaxis_transform())


def _marker_height(index, count):
    return 0.035 + 0.095 * index / max(1, count - 1)


def _geometry_figure(plt, studies, colors):
    fig, axes = plt.subplot_mosaic(
        [["span", "area", "stall"], ["ar", "mac", "stall"]],
        figsize=(13, 6), layout="constrained",
    )
    fig.suptitle("Wing geometry and preliminary stall speed")
    names = list(studies)
    bars = [colors[name] for name in names]
    for key, field, label in (
        ("span", "span_m", "Wing span [m]"),
        ("area", "reference_area_m2", "Wing reference area [m²]"),
        ("ar", "aspect_ratio", "Wing aspect ratio [-]"),
        ("mac", "mac_m", "Wing MAC [m]"),
    ):
        ax = axes[key]
        ax.barh(names, [getattr(study.geometry, field) for study in studies.values()], color=bars)
        _label(ax, label, "")

    ax = axes["stall"]
    ax.set_yticks(range(len(names)), labels=names)
    ax.set_ylim(-0.5, len(names) - 0.5)
    for y, (name, study) in enumerate(studies.items()):
        speed = study.stall.speed_mps
        if speed is None:
            ax.text(0.03, y, "Unavailable", transform=ax.get_yaxis_transform(), va="center")
        else:
            ax.barh(y, speed, color=colors[name])
            method = study.stall.method
            caption = {
                "interpolated_sampled_lift_limit": "interpolated",
                "fixed_cl_at_reference_speed": "fixed CL",
                "sampled_lift_equals_weight": "at sampled speed",
            }[method]
            ax.text(speed / 2, y, f"{speed:.2f} ({caption})", ha="center", va="center",
                    color="white", fontsize=9, fontweight="bold")
    _label(ax, "Estimated wing-based stall speed [m/s]", "")
    return fig


def _velocity_figure(plt, studies, colors):
    from matplotlib.lines import Line2D

    fig, grid = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    fig.suptitle("Velocity comparison  •  × at bottom = unavailable or infeasible")
    peak_axis, *level_axes = grid.flat
    series = (
        ("alpha_deg", "Required wing angle of attack [deg]"),
        ("required_thrust_n", "Estimated aircraft thrust required [N]"),
        ("aerodynamic_power_w", "Estimated aircraft aerodynamic power [W]"),
    )
    _label(peak_axis, "Velocity [m/s]", "Sampled wing maximum lift coefficient [-]")
    for ax, (_, label) in zip(level_axes, series):
        _label(ax, "Velocity [m/s]", label)

    for index, (name, study) in enumerate(studies.items()):
        color = colors[name]
        marker_height = _marker_height(index, len(studies))
        flights = list(study.flights.values())
        speed = [flight.velocity_mps for flight in flights]
        peaks = [flight.sampled_peak for flight in flights]
        peak_axis.plot(speed, [peak.cl_max if peak else float("nan") for peak in peaks],
                       color=color, label=name)
        for v, peak in zip(speed, peaks):
            if peak:
                bracketed = peak.coverage == "bracketed_sampled_peak"
                peak_axis.plot(v, peak.cl_max, "o", color=color,
                               markerfacecolor=color if bracketed else "none")
        missing_peaks = [v for v, peak in zip(speed, peaks) if peak is None]
        _mark_unavailable(peak_axis, missing_peaks, color, marker_height)
        infeasible = [flight.velocity_mps for flight in flights if flight.level_flight is None]
        for ax, (field, _) in zip(level_axes, series):
            values = [getattr(f.level_flight, field) if f.level_flight else float("nan")
                      for f in flights]
            ax.plot(speed, values, "o-", color=color)
            _mark_unavailable(ax, infeasible, color, marker_height)

    handles, _ = peak_axis.get_legend_handles_labels()
    handles.append(Line2D([], [], color="0.35", marker="o", markerfacecolor="none",
                          linestyle="none", label="Sampled peak without a valid bracket"))
    peak_axis.legend(handles=handles, fontsize="small")
    return fig


def _speed_figure(plt, v, studies, colors):
    from matplotlib.lines import Line2D

    fig, axes = plt.subplot_mosaic(
        [["lift", "lift", "drag", "drag", "ld", "ld"],
         ["level", "level", "level", "peak", "peak", "peak"]],
        figsize=(13, 7), layout="constrained",
    )
    fig.suptitle(f"{v:g} m/s  •  × at bottom of lift curve = invalid angle sample")
    _label(axes["lift"], "Wing angle of attack [deg]", "Wing lift coefficient [-]")
    _label(axes["drag"], "Drag coefficient [-]", "Lift coefficient [-]", "Drag polar")
    _label(axes["ld"], "Lift coefficient [-]", "Lift-to-drag ratio [-]")
    _label(axes["level"], "Spanwise position [m]", "Lift per span [N/m]", "Steady level flight")
    _label(axes["peak"], "Spanwise position [m]", "Lift per span [N/m]", "Sampled wing CL peak")
    axes["level"].sharex(axes["peak"])

    handles, unavailable = [], []
    for index, (name, study) in enumerate(studies.items()):
        flight = study.flights.get(v)
        if flight is None:
            continue
        color = colors[name]
        label = f"{name} (zero added drag)" if study.additional_cd == 0.0 else name
        handles.append(Line2D([], [], color=color, lw=2, label=label))
        if flight.sweep is not None:
            sweep = flight.sweep
            axes["lift"].plot(sweep.alpha_deg, sweep.CL.where(sweep.valid), ".-", color=color)
            _mark_unavailable(axes["lift"], sweep.loc[~sweep.valid, "alpha_deg"],
                              color, _marker_height(index, len(studies)))
        if flight.polar is not None:
            # Keep gaps where the sweep lost validity instead of joining across them.
            polar = sweep.where(sweep.alpha_deg.isin(flight.polar.alpha_deg), axis=0)
            axes["drag"].plot(polar.CD, polar.CL, ".-", color=color)
            axes["ld"].plot(polar.CL, polar.wing_lift_to_drag, ".-", color=color)
            axes["drag"].plot(polar.CD_aircraft, polar.CL, "--", color=color)
            axes["ld"].plot(polar.CL, polar.aircraft_lift_to_drag, "--", color=color)
        for key, point in (("level", flight.level_flight), ("peak", flight.sampled_peak)):
            if point is not None:
                axes[key].plot(point.spanwise.y, point.spanwise.lift_per_span, ".-", color=color)
        if flight.level_flight is None:
            unavailable.append(f"{name} ({_level_status(flight)})")
    handles.extend([
        Line2D([], [], color="0.35", label="Isolated wing"),
        Line2D([], [], color="0.35", linestyle="--", label="Estimated aircraft"),
    ])
    axes["drag"].legend(handles=handles, fontsize="small")
    if unavailable:
        if not axes["level"].lines:
            axes["level"].set_yticks([])
        axes["level"].text(0.02, 0.98, "Unavailable\n" + "\n".join(unavailable),
                           transform=axes["level"].transAxes, va="top", fontsize="small",
                           bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9})
    return fig


def plot_comparison(studies: dict[str, AircraftEvaluation]):
    """Build figures with the same configuration colors across the study."""
    import matplotlib.pyplot as plt

    colors = dict(zip(studies, cycle(plt.rcParams["axes.prop_cycle"].by_key()["color"])))
    figures = {
        "geometry_and_stall": _geometry_figure(plt, studies, colors),
        "velocity_comparison": _velocity_figure(plt, studies, colors),
    }
    velocities = sorted({v for study in studies.values() for v in study.flights})
    for v in velocities:
        speed_label = str(v).removesuffix(".0")
        figures[f"sweep_{speed_label}_mps"] = _speed_figure(plt, v, studies, colors)
    return figures


def report_tail_studies(studies):
    """Print nominal results and each sensitivity's separate governing cases."""
    print("\nPreliminary V-tail sizing with fixed wing incidence")
    print("Directional stability, trim-force capability and overall tail area are unevaluated.")
    print("Wing lift checks use sampled bounds only. Achievable trim remains unevaluated.")
    force_rows, area_rows = [], []
    for name, study in studies.items():
        print(f"\n  {name} at {study.settings.sizing_velocity_mps:g} m/s")
        fit = study.fit
        if fit is not None:
            interval = fit.actual_interval_deg
            coverage = f"{interval[0]:g} to {interval[1]:g} deg" if interval else "unavailable"
            print(f"    LLT lift curve: {fit.sample_count} samples, {coverage}, "
                  f"slope {_number(fit.slope_per_rad)} /rad, R^2 {_number(fit.r_squared)}")
        if study.issue:
            print(f"    Sizing unavailable. {study.issue}")
            print(f"    Wing lift: {study.nominal_wing_lift.status.replace('_', ' ')}")
            continue

        nominal = study.nominal
        force, area, equivalent = nominal.force, nominal.longitudinal, nominal.equivalent
        settings = study.settings
        print(f"    Nominal CG {settings.cg_percent_mac:g}% MAC, "
              f"AC-to-AC arm {settings.tail_arm_m:g} m, "
              f"dihedral {settings.tail_dihedral_deg:g} deg, "
              f"downwash gradient {nominal.case.downwash_gradient:.4f}")
        force_rows.append({
            "Configuration": name,
            "Tail force [N]": _number(force.vertical_tail_force_n if force else None),
            "Wing lift [N]": _number(force.required_wing_lift_n if force else None),
            "Tail moment about CG [N m]": _number(
                force.tail_pitching_moment_about_cg_nm if force else None,
            ),
            "Required wing CL": _number(study.nominal_wing_lift.required_cl),
            "Wing lift status": study.nominal_wing_lift.status.replace("_", " "),
        })
        area_rows.append({
            "Configuration": name,
            "Physical min [m^2]": _number(area.minimum_area_m2 if area else None),
            "S_h [m^2]": _number(equivalent.horizontal_area_m2 if equivalent else None),
            "S_v [m^2]": _number(equivalent.vertical_area_m2 if equivalent else None),
            "S_t/S_w": _number(equivalent.tail_to_wing_area_ratio if equivalent else None),
            "V_h": _number(equivalent.horizontal_volume_coefficient if equivalent else None),
            "V_v": _number(equivalent.vertical_volume_coefficient if equivalent else None),
            "Achieved SM": _number(area.achieved_static_margin if area else None),
            "Status": nominal.status,
        })
        if study.sampled_wing_cl_range is not None:
            cl_min, cl_max = study.sampled_wing_cl_range
            print(f"    Valid sampled wing CL range {cl_min:.4f} to {cl_max:.4f}")
        lift_rows = []
        for parameter, label in SENSITIVITIES:
            sensitivity = study.sensitivities[parameter]
            env = sensitivity.envelope
            area_range = env.calculated_longitudinal_area_range_m2
            print(f"    {label} varied alone")
            print(f"      Signed force range {_number(env.minimum_signed_tail_force_n)} to "
                  f"{_number(env.maximum_signed_tail_force_n)} N")
            if env.maximum_absolute_force_case:
                print(f"      Largest |force| {env.maximum_absolute_tail_force_n:.4f} N at "
                      f"{env.maximum_absolute_force_case.case.name}")
            if area_range:
                print(f"      Calculated minimum areas {area_range[0]:.5f} to {area_range[1]:.5f} "
                      f"m^2, largest at {env.largest_longitudinal_area_case.case.name}")
            else:
                print("      Longitudinal minimum area unavailable")
            for failed in env.cases_with_issues:
                print(f"      {failed.case.name} ({failed.status}) - {' '.join(failed.issues)}")
            for case_name, lift in sensitivity.wing_lift_checks.items():
                if case_name != nominal.case.name:
                    lift_rows.append({
                        "Case": case_name,
                        "Required wing CL": _number(lift.required_cl),
                        "Wing lift status": lift.status.replace("_", " "),
                    })
        if lift_rows:
            print("\n    Sensitivity case wing lift checks")
            print(pd.DataFrame(lift_rows).to_string(index=False))
    if force_rows:
        print("\n  Nominal force equilibrium")
        print(pd.DataFrame(force_rows).to_string(index=False))
        print("\n  Nominal longitudinal sizing and equivalent tail quantities")
        print(pd.DataFrame(area_rows).to_string(index=False))


def plot_tail_comparison(studies):
    """Compare the available one-parameter studies using the wing plot colors."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, grid = plt.subplots(2, 3, figsize=(14, 8), layout="constrained")
    colors = dict(zip(studies, cycle(plt.rcParams["axes.prop_cycle"].by_key()["color"])))
    handles = [
        Line2D([], [], color=colors[name], label=f"{name} ({s.settings.sizing_velocity_mps:g} m/s)")
        for name, s in studies.items() if s.sensitivities
    ]
    handles.append(Line2D([], [], color="0.35", marker="*", linestyle="none", label="Nominal"))
    panels = [(parameter, label, False) for parameter, label in SENSITIVITIES]
    panels.extend((parameter, label, True) for parameter, label in SENSITIVITIES[:2])
    for ax, (parameter, label, force_plot) in zip(grid.flat, panels):
        y_label = "Signed vertical tail force [N]" if force_plot else "Longitudinal minimum [m²]"
        _label(ax, label, y_label)
        for index, (name, study) in enumerate(studies.items()):
            if parameter not in study.sensitivities:
                continue
            series = study.sensitivities[parameter]
            values = []
            for case in series.envelope.cases:
                if force_plot:
                    value = case.force.vertical_tail_force_n if case.force else None
                else:
                    value = case.longitudinal.minimum_area_m2 if case.longitudinal else None
                values.append(value)
            x = series.sample_values
            y = [float("nan") if value is None else value for value in values]
            lo, hi = getattr(study.settings, f"{parameter}_range")
            ax.plot(x, [value if lo <= sample <= hi else float("nan")
                        for sample, value in zip(x, y)], ".-", color=colors[name])
            nominal_x = getattr(study.settings, parameter)
            ax.plot(nominal_x, y[x.index(nominal_x)], "*", ms=12, color=colors[name])
            _mark_unavailable(ax, [sample for sample, value in zip(x, values) if value is None],
                              colors[name], _marker_height(index, len(studies)))
    unavailable = [name for name, study in studies.items() if study.issue]
    subtitle = "x at bottom = unavailable requirement"
    if unavailable:
        subtitle += f" | Sizing unavailable for {', '.join(unavailable)}"
    fig.suptitle(f"Preliminary V-tail sensitivities | one input varied at a time\n{subtitle}")
    grid[0, 0].legend(handles=handles, fontsize="small")
    return fig


def report_glide_studies(studies):
    """Report sampled optima, coverage, and a level-flight-power cross-check."""
    print("\nPreliminary steady unpowered glide. Sink rate is positive downward.")
    print("Force equilibrium only. Trim and control authority remain unevaluated.")
    rows = []
    for name, references in studies.items():
        for evaluation in references.values():
            description = f"{name} / {evaluation.inputs.label}"
            speeds = [p.true_airspeed_mps for p in evaluation.points]
            if not speeds:
                print(f"  {description}: no evaluated speeds")
                continue
            inputs = evaluation.inputs
            print(f"  {description}: {inputs.mass_kg:g} kg, "
                  f"additional drag area {_number(inputs.additional_drag_area_m2)} m^2, "
                  f"{min(speeds):g} to {max(speeds):g} m/s ({len(speeds)} speeds)")
            for label, optimum in (("Best glide ratio [-]", evaluation.best_glide),
                                   ("Minimum downward sink [m/s]", evaluation.minimum_sink)):
                rows.append({
                    "Reference": description, "Sampled optimum": label,
                    "Value": _number(optimum.value if optimum else None),
                    "V [m/s]": _number(optimum.true_airspeed_mps if optimum else None, 2),
                    "Coverage": optimum.coverage.replace("_", " ") if optimum else "unavailable",
                })
                if optimum and len(optimum.tied_speeds_mps) > 1:
                    print(f"    {label} tied at {optimum.tied_speeds_mps} m/s")
            for point in evaluation.points:
                if not point.equilibrium_valid:
                    print(f"    {point.true_airspeed_mps:g} m/s: {point.status}. {point.detail}")
            paired = [p for p in evaluation.points
                      if p.equilibrium_valid and p.shallow_sink_rate_mps is not None]
            if paired:
                delta = max(abs(p.performance.sink_rate_mps - p.shallow_sink_rate_mps)
                            for p in paired)
                print(f"    Max |exact sink - level-flight power / weight|: {delta:.5f} m/s "
                      f"across {len(paired)} paired points")
    if rows:
        print(pd.DataFrame(rows).to_string(index=False))


def plot_glide_comparison(studies):
    """Plot generic glide evaluations with explicit gaps at unavailable speeds."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    colors = dict(zip(studies, cycle(plt.rcParams["axes.prop_cycle"].by_key()["color"])))
    figures = {}
    for filename, metric, optimum_field, y_label, title in (
        ("glide_ratio", "glide_ratio", "best_glide", "Glide ratio [-]", "Glide ratio"),
        ("sink_polar", "sink_rate_mps", "minimum_sink", "Sink rate [m/s], positive downward",
         "Sink polar"),
    ):
        fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
        _label(ax, "True airspeed [m/s]", y_label, title)
        handles, styles = [], {}
        series = [(name, ref, evaluation) for name, refs in studies.items()
                  for ref, evaluation in refs.items()]
        for index, (name, ref, evaluation) in enumerate(series):
            color = colors[name]
            style = styles.setdefault(ref, ("-", "--", "-.", ":")[len(styles) % 4])
            x = [p.true_airspeed_mps for p in evaluation.points]
            y = [getattr(p.performance, metric) if p.equilibrium_valid else float("nan")
                 for p in evaluation.points]
            ax.plot(x, y, marker=".", linestyle=style, color=color)
            optimum = getattr(evaluation, optimum_field)
            if optimum is not None:
                ax.plot(optimum.true_airspeed_mps, optimum.value, "*", color=color, ms=11)
            missing = [p.true_airspeed_mps for p in evaluation.points if not p.equilibrium_valid]
            if missing:
                _mark_unavailable(ax, missing, color, _marker_height(index, len(series)))
        # Color identifies configuration. Line style identifies the data provider/reference.
        handles.extend(Line2D([], [], color=color, label=name) for name, color in colors.items())
        labels = {ref: evaluation.inputs.label for _, ref, evaluation in series}
        handles.extend(Line2D([], [], color="0.35", linestyle=style, label=labels[ref])
                       for ref, style in styles.items())
        handles.extend([
            Line2D([], [], color="0.35", marker="*", linestyle="none", label="Sampled optimum"),
            Line2D([], [], color="0.35", marker="x", linestyle="none",
                   label="Unavailable at lower edge"),
        ])
        ax.legend(handles=handles, fontsize="small")
        figures[filename] = fig
    return figures


def _wing_design_for_export(name):
    wing_args = wing_kwargs(CONFIGURATIONS[name]["design_variables"])
    return {key: wing_args[arg] for key, arg in WING_KEYS.items()}


def _solver_settings_for_export(settings):
    return {
        "xfoil_path": str(settings.xfoil_path),
        "xfoil_workers": settings.xfoil_workers,
        "cache_dir": str(settings.cache_dir) if settings.cache_dir is not None else None,
        "xfoil": asdict(settings.xfoil),
        "n_wing_panels": settings.n_wing_panels,
        "n_llt_panels": settings.n_llt_panels,
        "n_re": settings.n_re,
        "re_floor": settings.re_floor,
        "alphas_deg": settings.alphas_deg,
    }


def _write_study_json(destination, payload):
    def json_value(value):
        if isinstance(value, np.generic):
            return value.item()
        raise TypeError(f"Unsupported JSON value: {type(value).__name__}")

    destination.write_text(
        json.dumps(payload, indent=2, allow_nan=False, default=json_value) + "\n",
        encoding="utf-8",
    )


def _export_tail_studies(destination, tail_studies, settings):
    _write_study_json(destination, {
        "model_id": "dbf.preliminary_v_tail.longitudinal.v1",
        "schema_version": 2,
        "aerodynamic_solver_settings": _solver_settings_for_export(settings),
        "configurations": {
            name: {**asdict(study), "wing_design_variables": _wing_design_for_export(name)}
            for name, study in tail_studies.items()
        },
    })


def _export_glide_studies(destination, glide_studies, settings):
    _write_study_json(destination, {
        "model_id": GLIDE_MODEL_ID,
        "schema_version": 1,
        "aerodynamic_solver_settings": _solver_settings_for_export(settings),
        "configurations": {
            name: {
                "wing_design_variables": _wing_design_for_export(name),
                "references": {ref: asdict(evaluation) for ref, evaluation in references.items()},
            }
            for name, references in glide_studies.items()
        },
    })


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", nargs="+", choices=CONFIGURATIONS, metavar="NAME",
                        help=f"evaluate selected configurations ({', '.join(CONFIGURATIONS)})")
    parser.add_argument("--xfoil", metavar="PATH", help="override the XFOIL executable path")
    parser.add_argument("--no-plot", action="store_true", help="skip opening plot windows")
    parser.add_argument("--tail-study", action=argparse.BooleanOptionalAction,
                        default=TAIL_STUDY_ENABLED, help="run preliminary V-tail sizing")
    parser.add_argument("--glide-study", action=argparse.BooleanOptionalAction,
                        default=GLIDE_STUDY_ENABLED, help="run preliminary unpowered glide")
    parser.add_argument("--save-plots", type=Path, metavar="DIRECTORY",
                        help="save PNGs and JSON for enabled tail and glide studies")
    args = parser.parse_args(argv)
    xfoil = args.xfoil or XFOIL_EXECUTABLE or AERO_SETTINGS.xfoil_path
    settings = replace(AERO_SETTINGS, xfoil_path=xfoil)

    print(f"XFOIL executable: {xfoil}")
    print("Preliminary untrimmed main-wing aerodynamics. Estimated aircraft drag adds only "
          "the assumed non-wing drag area. Wing results exclude tail forces, trim and "
          "propulsion efficiency. Sampled peaks do not verify stall.")
    studies = {}
    names = args.config or CONFIGURATIONS
    for name in dict.fromkeys(names):
        try:
            studies[name] = evaluate_aircraft(**CONFIGURATIONS[name], aero_settings=settings)
        except FileNotFoundError as exc:
            parser.error(f"{exc}. Set XFOIL_PATH or supply --xfoil PATH.")
        except (KeyError, ValueError) as exc:
            parser.error(f"{name}: {exc}")
        report(name, studies[name])

    tail_studies = {}
    if args.tail_study:
        for name, aircraft in studies.items():
            try:
                overrides = dict(TAIL_STUDY_OVERRIDES.get(name, {}))
                sources: dict[str, TailAssumptionSource] = {
                    **TAIL_STUDY_SETTINGS.provenance_overrides,
                    **overrides.pop("provenance_overrides", {}),
                }
                tail_settings = replace(TAIL_STUDY_SETTINGS, provenance_overrides=sources,
                                        **overrides)
                tail_studies[name] = evaluate_tail_study(name, aircraft, tail_settings)
            except (TypeError, ValueError) as exc:
                parser.error(f"{name} tail study: {exc}")
        report_tail_studies(tail_studies)

    glide_studies = {}
    if args.glide_study:
        glide_studies = {
            name: evaluate_aircraft_glide(name, aircraft, rho_kg_m3=init.rho, g_mps2=init.g)
            for name, aircraft in studies.items()
        }
        report_glide_studies(glide_studies)

    if args.save_plots or not args.no_plot:
        import matplotlib.pyplot as plt

        figures = plot_comparison(studies)
        if any(study.sensitivities for study in tail_studies.values()):
            figures["tail_sensitivities"] = plot_tail_comparison(tail_studies)
        if glide_studies:
            figures.update(plot_glide_comparison(glide_studies))
        if args.save_plots:
            try:
                args.save_plots.mkdir(parents=True, exist_ok=True)
                for filename, figure in figures.items():
                    figure.savefig(args.save_plots / f"{filename}.png", dpi=150)
                if tail_studies:
                    destination = args.save_plots / "tail_sizing_cases.json"
                    _export_tail_studies(destination, tail_studies, settings)
                    print(f"Saved tail sizing cases to {destination}")
                if glide_studies:
                    destination = args.save_plots / "glide_results.json"
                    _export_glide_studies(destination, glide_studies, settings)
                    print(f"Saved glide results to {destination}")
            except OSError as exc:
                parser.error(f"Could not save figures: {exc}")
            print(f"Saved {len(figures)} figures to {args.save_plots}")
        if not args.no_plot:
            plt.show()
        for figure in figures.values():
            plt.close(figure)
    return studies


if __name__ == "__main__":
    main()
