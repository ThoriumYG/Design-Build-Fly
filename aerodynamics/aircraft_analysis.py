"""Standalone preliminary evaluation of an untrimmed aircraft main wing.

The wing supplies all lift. Additional equivalent drag area is constant with
speed and angle of attack and contributes q * drag_area to drag. The lifting
line already includes wing profile and induced drag. Tailplane aerodynamics,
stability, trim, and propulsion efficiency are outside this model.

Inputs and dimensional results use SI. Angle of attack and the existing wing
twist input use degrees, and the existing spar-position input is percent chord.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import isclose, isfinite

import pandas as pd

import initializations as init
from aerodynamics.aerodynamics import (
    AeroModel,
    AeroSettings,
    required_lift_coefficient,
    stall_speed,
    wing_kwargs,
)
from aerodynamics.lifting_line import LLTResult
from aerodynamics.xfoil_interface import PolarDatabase, XfoilRunner


@dataclass(frozen=True)
class WingGeometry:
    span_m: float
    reference_area_m2: float
    aspect_ratio: float
    mac_m: float


@dataclass(frozen=True)
class SampledPeak:
    """Maximum valid sampled CL, with local peak evidence and full-span loads.

    A bracketed peak has lower valid samples immediately on either side. It
    indicates a local turnover in the model sweep at this speed. Physical
    stall remains unverified for every coverage status.
    """

    cl_max: float
    alpha_deg: float
    coverage: str
    spanwise: pd.DataFrame


@dataclass(frozen=True)
class LevelFlight:
    alpha_deg: float
    cl: float
    wing_cm: float
    wing_cd: float
    aircraft_cd: float
    wing_lift_to_drag: float
    aircraft_lift_to_drag: float
    drag_n: float
    required_thrust_n: float
    aerodynamic_power_w: float
    spanwise: pd.DataFrame
    residual: float


@dataclass(frozen=True)
class FlightEvaluation:
    """Results at one speed. A failed sweep leaves the sweep and polar absent.

    The sweep retains solver diagnostics and all sampled angles. The polar
    contains the valid increasing-CL branch from near zero lift to the sampled
    peak. Cm in both tables is the integrated wing section moment from LLT.
    Spanwise tables use full-span panel control points, with y and panel width
    in m and lift_per_span in N/m.

    level_flight is present only for a feasible point. A request outside the
    valid sampled CL range is infeasible within the evaluated envelope.
    """

    velocity_mps: float
    required_cl: float
    sweep: pd.DataFrame | None
    polar: pd.DataFrame | None
    sampled_peak: SampledPeak | None
    level_flight: LevelFlight | None
    level_flight_status: str
    diagnostics: tuple[str, ...]


@dataclass(frozen=True)
class StallEstimate:
    """Preliminary untrimmed estimate based on speed-specific sampled peaks.

    The bracketed estimate linearly interpolates the lift-minus-weight residual
    between two evaluated speeds. The fixed-CL estimate holds CL_max at one
    reference speed, neglecting the change in Reynolds number from that speed
    to the estimate. The fallback selects the reference closest to its own
    fixed-CL estimate. Both inherit the sweep's sampling and polar coverage limits.
    """

    speed_mps: float | None
    method: str
    reference_velocities_mps: tuple[float, ...]


@dataclass(frozen=True)
class AircraftEvaluation:
    geometry: WingGeometry
    mass_kg: float
    additional_drag_area_m2: float
    additional_cd: float
    flights: dict[float, FlightEvaluation]
    stall: StallEstimate


def evaluate_aircraft(
    design_variables: Mapping[str, object],
    mass_kg: float,
    additional_drag_area_m2: float,
    velocities_mps: Iterable[float],
    *,
    aero_settings: AeroSettings,
) -> AircraftEvaluation:
    """Evaluate steady level flight using the supplied mass and wing design.

    The supplied drag area is the sole source of additional drag, including
    when aero_settings defines DragComponents for other callers. Atmosphere
    and gravity come from the existing repository defaults. Required thrust
    equals drag along the flight path and aerodynamic power is drag times
    freestream velocity.

    This evaluator owns its model and in-memory caches. AeroSettings controls
    XFOIL and any on-disk cache without changing global aerodynamic settings.
    """
    mass = float(mass_kg)
    drag_area = float(additional_drag_area_m2)
    velocities = tuple(sorted({float(v) for v in velocities_mps}))
    if not isfinite(mass) or mass <= 0.0:
        raise ValueError("mass_kg must be finite and positive")
    if not isfinite(drag_area) or drag_area < 0.0:
        raise ValueError("additional_drag_area_m2 must be finite and nonnegative")
    if not velocities or any(not isfinite(v) or v <= 0.0 for v in velocities):
        raise ValueError("velocities_mps must contain finite, positive speeds")
    if len({round(v, 6) for v in velocities}) != len(velocities):
        raise ValueError("distinct speeds must have distinct AeroModel cache keys (6 decimals)")

    wing_args = wing_kwargs(design_variables)
    runner = XfoilRunner(aero_settings.xfoil_path, max_workers=aero_settings.xfoil_workers)
    database = PolarDatabase(
        runner, aero_settings.xfoil, cache_dir=aero_settings.cache_dir,
        verbose=aero_settings.verbose,
    )
    model = AeroModel(wing_args, aero_settings, database)
    geometry = WingGeometry(model.span, model.S, model.AR, model.mac)
    additional_cd = drag_area / model.S
    flights = {
        v: _evaluate_speed(model, v, mass, additional_cd) for v in velocities
    }
    return AircraftEvaluation(
        geometry, mass, drag_area, additional_cd, flights, _estimate_stall(model, mass, flights),
    )


def _evaluate_speed(
    model: AeroModel, v: float, mass: float, additional_cd: float,
) -> FlightEvaluation:
    condition = model.condition(v)
    required_cl = required_lift_coefficient(mass, model.S, v, rho=condition.rho)
    below_floor = int((condition.reynolds(model.geom.chord) < model.settings.re_floor).sum())
    diagnostics = []
    if below_floor:
        diagnostics.append(
            f"{below_floor}/{model.geom.n} panels use the Reynolds-number floor "
            f"({model.settings.re_floor:g})."
        )
    try:
        table, results = model.sweep(v)
    except ValueError as exc:
        # TabulatedSections raises this when XFOIL data cannot support a panel.
        if not str(exc).startswith("No usable polar data around alpha=0"):
            raise
        diagnostics.append(str(exc))
        return FlightEvaluation(
            v, required_cl, None, None, None, None, "no_usable_polars", tuple(diagnostics),
        )

    sweep = table.assign(
        CD_aircraft=table["CD"] + additional_cd,
        wing_lift_to_drag=table["L/D"],
        warnings=[tuple(result.warnings) for result in results],
    )
    sweep["aircraft_lift_to_drag"] = sweep.CL / sweep.CD_aircraft
    valid = sweep[sweep.valid]
    if valid.empty:
        return FlightEvaluation(
            v, required_cl, sweep, None, None, None, "no_valid_samples", tuple(diagnostics),
        )

    peak_index = valid.CL.idxmax()
    peak_result = results[peak_index]
    if peak_index == 0 or peak_index == len(sweep) - 1:
        coverage = "sweep_boundary"
    else:
        neighbors = sweep.iloc[[peak_index - 1, peak_index + 1]]
        if not neighbors.valid.all():
            coverage = "invalid_adjacent_samples"
        elif (neighbors.CL < peak_result.CL).all():
            coverage = "bracketed_sampled_peak"
        else:
            coverage = "sampled_plateau"
    peak = SampledPeak(
        peak_result.CL, peak_result.alpha_deg, coverage, _spanwise(peak_result),
    )

    # AeroModel defines the increasing-CL polar. Select its rows to retain
    # alpha, pitching moment, drag breakdown, and diagnostics with the polar.
    polar_cl, _ = model.wing_polar(v)
    polar = valid.drop_duplicates("CL").set_index("CL", drop=False).loc[polar_cl].reset_index(
        drop=True,
    )
    level, status, point_diagnostics = _level_flight(
        model, v, required_cl, float(valid.CL.iloc[0]), peak.cl_max, additional_cd,
    )
    diagnostics.extend(point_diagnostics)
    return FlightEvaluation(
        v, required_cl, sweep, polar, peak, level, status, tuple(diagnostics),
    )


def _level_flight(
    model: AeroModel, v: float, required_cl: float, min_cl: float, max_cl: float,
    additional_cd: float,
) -> tuple[LevelFlight | None, str, tuple[str, ...]]:
    if required_cl > max_cl:
        return None, "above_sampled_cl_max", ()
    if required_cl < min_cl:
        return None, "below_sweep_cl_range", ()
    try:
        result = model.solve_for_CL(required_cl, v)
    except (ValueError, RuntimeError) as exc:
        return None, "level_flight_solve_failed", (str(exc),)
    if not result.converged or result.n_out_of_range:
        return None, "invalid_level_flight_solution", tuple(result.warnings)
    if not isclose(result.CL, required_cl, rel_tol=1e-6, abs_tol=1e-8):
        return None, "level_flight_cl_mismatch", (f"Solved CL was {result.CL:.8g}.",)

    aircraft_cd = result.CD + additional_cd
    if not isfinite(aircraft_cd) or aircraft_cd <= 0.0 or result.CD <= 0.0:
        return None, "invalid_level_flight_drag", ()
    drag = result.condition.q * model.S * aircraft_cd
    point = LevelFlight(
        result.alpha_deg, result.CL, result.Cm, result.CD, aircraft_cd,
        result.CL / result.CD, result.CL / aircraft_cd,
        drag, drag, drag * v, _spanwise(result), result.residual,
    )
    return point, "feasible", ()


def _spanwise(result: LLTResult) -> pd.DataFrame:
    return result.spanwise().assign(panel_width_m=result.geometry.dy)


def _estimate_stall(
    model: AeroModel, mass: float, flights: dict[float, FlightEvaluation],
) -> StallEstimate:
    # Find the first upward crossing between adjacent requested speeds with
    # valid positive sampled lift limits. Never bridge a missing sweep.
    fixed_cl_estimates = {}
    previous = None
    for v, flight in flights.items():
        peak = flight.sampled_peak
        if peak is None or peak.cl_max <= 0.0:
            previous = None
            continue
        condition = model.condition(v)
        residual = condition.q * model.S * peak.cl_max - mass * init.g
        if isclose(residual, 0.0, abs_tol=1e-9):
            return StallEstimate(v, "sampled_lift_equals_weight", (v,))
        if previous is not None and previous[1] < 0.0 < residual:
            lo, residual_lo = previous
            speed = lo + (v - lo) * (-residual_lo) / (residual - residual_lo)
            return StallEstimate(speed, "interpolated_sampled_lift_limit", (lo, v))
        previous = v, residual
        fixed_cl_estimates[v] = stall_speed(mass, model.S, peak.cl_max, rho=condition.rho)

    if not fixed_cl_estimates:
        return StallEstimate(None, "unavailable", ())
    # Use the reference whose constant-CL estimate is closest to its own
    # evaluated speed, minimizing the speed change at fixed geometry.
    ref = min(fixed_cl_estimates, key=lambda v: abs(fixed_cl_estimates[v] - v))
    return StallEstimate(fixed_cl_estimates[ref], "fixed_cl_at_reference_speed", (ref,))
