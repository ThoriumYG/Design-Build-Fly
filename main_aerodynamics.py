"""Compare preliminary aerodynamic configurations. Run python main_aerodynamics.py."""

from __future__ import annotations

import argparse
from dataclasses import replace
from itertools import cycle
from pathlib import Path

import pandas as pd

from aerodynamics.aircraft_analysis import AircraftEvaluation, evaluate_aircraft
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
    "shorter-wing": {
        "design_variables": {**BASELINE_DESIGN, "wing_span": 1.8},  # Example wing change [m].
        "mass_kg": 2.2,
        "additional_drag_area_m2": 0.012,  # Illustrative non-wing drag area [m^2].
        "velocities_mps": (8.0, 12.0, 20.0),
    },
}

# Set an absolute executable path here or leave None to use AERO_SETTINGS.
# The command-line --xfoil option takes precedence.
XFOIL_EXECUTABLE = None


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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", nargs="+", choices=CONFIGURATIONS, metavar="NAME",
                        help=f"evaluate selected configurations ({', '.join(CONFIGURATIONS)})")
    parser.add_argument("--xfoil", metavar="PATH", help="override the XFOIL executable path")
    parser.add_argument("--no-plot", action="store_true", help="skip opening plot windows")
    parser.add_argument("--save-plots", type=Path, metavar="DIRECTORY", help="save figures as PNGs")
    args = parser.parse_args(argv)
    xfoil = args.xfoil or XFOIL_EXECUTABLE or AERO_SETTINGS.xfoil_path
    settings = replace(AERO_SETTINGS, xfoil_path=xfoil)

    print(f"XFOIL executable: {xfoil}")
    print("Preliminary untrimmed main-wing aerodynamics. Estimated aircraft drag adds only "
          "the assumed non-wing drag area. Tailplane aerodynamics, stability, trim, and "
          "propulsion efficiency are outside the study. Sampled peaks do not verify stall.")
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

    if args.save_plots or not args.no_plot:
        import matplotlib.pyplot as plt

        figures = plot_comparison(studies)
        if args.save_plots:
            try:
                args.save_plots.mkdir(parents=True, exist_ok=True)
                for filename, figure in figures.items():
                    figure.savefig(args.save_plots / f"{filename}.png", dpi=150)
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
