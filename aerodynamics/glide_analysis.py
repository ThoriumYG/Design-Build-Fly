"""Steady, straight glide from ordered aerodynamic samples at each airspeed."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from math import atan2, cos, hypot, isfinite, sin, ulp
from typing import TYPE_CHECKING, TypeGuard

if TYPE_CHECKING:
    from aerodynamics.aircraft_analysis import AircraftEvaluation


MODEL_ID = "dbf.steady_glide.translational.v1"


@dataclass(frozen=True)
class GlideSample:
    """One ordered state on a supported branch. Angle of attack is optional metadata."""

    cl: float
    cd: float
    alpha_deg: float | None = None
    valid: bool = True
    trim_status: str = "unevaluated"


@dataclass(frozen=True)
class GlideSweep:
    true_airspeed_mps: float
    samples: tuple[GlideSample | None, ...]
    detail: str | None = None
    level_flight_power_w: float | None = None


@dataclass(frozen=True)
class GlideInputs:
    mass_kg: float
    reference_area_m2: float
    rho_kg_m3: float
    g_mps2: float
    aerodynamic_model_id: str
    label: str
    provenance: dict[str, str]
    limitations: tuple[str, ...] = ()
    additional_drag_area_m2: float | None = None

    def __post_init__(self):
        for value in (self.mass_kg, self.reference_area_m2, self.rho_kg_m3, self.g_mps2):
            if not isfinite(value) or value <= 0.0:
                raise ValueError("Glide mass, area, density and gravity must be positive and finite.")


@dataclass(frozen=True)
class GlideTolerances:
    force_abs_n: float = 1e-8
    force_rel: float = 1e-10
    segment_fraction: float = 1e-12
    tangent_force_ulps: int = 8

    def __post_init__(self):
        if not all(isfinite(x) and x > 0.0 for x in (
            self.force_abs_n, self.force_rel, self.segment_fraction,
        )) or self.segment_fraction >= 1.0:
            raise ValueError("Glide tolerances must be finite and positive, with fraction below 1.")
        if type(self.tangent_force_ulps) is not int or self.tangent_force_ulps < 1:
            raise ValueError("The tangent tolerance must be a positive number of ulps.")


@dataclass(frozen=True)
class GlideOperatingPoint:
    cl: float
    cd: float
    alpha_deg: float | None
    trim_status: str
    sample_indices: tuple[int, int]
    segment_fraction: float
    method: str


@dataclass(frozen=True)
class GlidePerformance:
    lift_n: float
    drag_n: float
    glide_angle_rad: float
    horizontal_speed_mps: float
    glide_ratio: float
    sink_rate_mps: float
    resultant_force_residual_n: float
    lift_balance_residual_n: float
    drag_balance_residual_n: float
    sink_identity_residual_mps: float


@dataclass(frozen=True)
class GlidePoint:
    true_airspeed_mps: float
    status: str
    equilibrium_valid: bool
    detail: str | None = None
    operating_point: GlideOperatingPoint | None = None
    performance: GlidePerformance | None = None
    shallow_sink_rate_mps: float | None = None
    root_count: int | None = 0


@dataclass(frozen=True)
class SampledOptimum:
    true_airspeed_mps: float
    value: float
    coverage: str
    tied_speeds_mps: tuple[float, ...]


@dataclass(frozen=True)
class GlideEvaluation:
    inputs: GlideInputs
    tolerances: GlideTolerances
    points: tuple[GlidePoint, ...]
    best_glide: SampledOptimum | None
    minimum_sink: SampledOptimum | None


def calculate_performance(
    true_airspeed_mps: float, lift_n: float, drag_n: float, weight_n: float,
) -> GlidePerformance:
    """Convert positive forces to glide kinematics and independent balance checks."""
    if not all(isfinite(x) and x > 0 for x in (true_airspeed_mps, lift_n, drag_n, weight_n)):
        raise ValueError("Glide speed, lift, drag and weight must be finite and positive.")
    gamma = atan2(drag_n, lift_n)
    sine, cosine = sin(gamma), cos(gamma)
    sink = true_airspeed_mps * sine
    return GlidePerformance(
        lift_n, drag_n, gamma, true_airspeed_mps * cosine, lift_n / drag_n, sink,
        hypot(lift_n, drag_n) - weight_n, lift_n - weight_n * cosine,
        drag_n - weight_n * sine, sink - true_airspeed_mps * drag_n / weight_n,
    )


def _interpolate(
    a: GlideSample, b: GlideSample, t: float, i: int, method: str,
) -> GlideOperatingPoint:
    alpha = None
    if (a.alpha_deg is not None and b.alpha_deg is not None
            and isfinite(a.alpha_deg) and isfinite(b.alpha_deg)):
        alpha = (1 - t) * a.alpha_deg + t * b.alpha_deg
    trim = (
        "unevaluated" if a.trim_status == b.trim_status == "unevaluated"
        else "interpolated_trim_unverified"
    )
    return GlideOperatingPoint(
        (1 - t) * a.cl + t * b.cl, (1 - t) * a.cd + t * b.cd,
        alpha, trim, (i, i + 1), t, method,
    )


def _usable(sample: GlideSample | None) -> TypeGuard[GlideSample]:
    return (sample is not None and sample.valid and isfinite(sample.cl)
            and isfinite(sample.cd) and sample.cd > 0)


def _segment_roots(a, b, i, q_area, weight, tolerance, tolerances):
    """Search both monotonic portions of the resultant magnitude on a segment."""
    dcl, dcd = b.cl - a.cl, b.cd - a.cd
    length_squared = dcl**2 + dcd**2
    if length_squared == 0:
        return []

    def residual(t):
        return q_area * hypot(a.cl + t * dcl, a.cd + t * dcd) - weight

    turn = -(a.cl * dcl + a.cd * dcd) / length_squared
    bounds = (0.0, turn, 1.0) if 0 < turn < 1 else (0.0, 1.0)
    roundoff = tolerances.tangent_force_ulps * ulp(weight)
    roots = []
    if len(bounds) == 3 and abs(residual(turn)) <= roundoff:
        roots.append(_interpolate(a, b, turn, i, "linear_coefficients_tangent"))
    for lo, hi in zip(bounds, bounds[1:]):
        f_lo, f_hi = residual(lo), residual(hi)
        tol_lo = tolerance if lo == 0 else roundoff
        tol_hi = tolerance if hi == 1 else roundoff
        if not ((f_lo < -tol_lo and f_hi > tol_hi) or (f_lo > tol_lo and f_hi < -tol_hi)):
            continue
        while hi - lo > tolerances.segment_fraction:
            middle = (lo + hi) / 2
            if middle == lo or middle == hi:
                break
            f_mid = residual(middle)
            if f_mid == 0:
                lo = hi = middle
                break
            if (f_mid < 0) == (f_lo < 0):
                lo, f_lo = middle, f_mid
            else:
                hi = middle
        roots.append(_interpolate(a, b, (lo + hi) / 2, i, "linear_coefficients_bisection"))
    return roots


def solve_glide_point(
    sweep: GlideSweep, inputs: GlideInputs, tolerances: GlideTolerances = GlideTolerances(),
) -> GlidePoint:
    """Find a unique physical equilibrium without bridging missing sample slots."""
    speed = sweep.true_airspeed_mps
    if not isfinite(speed) or speed <= 0:
        raise ValueError("Glide sweep speed must be finite and positive.")
    weight = inputs.mass_kg * inputs.g_mps2
    q_area = 0.5 * inputs.rho_kg_m3 * speed**2 * inputs.reference_area_m2
    force_tol = max(tolerances.force_abs_n, tolerances.force_rel * weight)
    power = sweep.level_flight_power_w
    shallow = power / weight if power is not None and isfinite(power) and power > 0 else None
    if not any(_usable(s) and s.cl > 0 for s in sweep.samples):
        return GlidePoint(
            speed, "aerodynamic_data_unavailable", False,
            sweep.detail or "No valid positive-lift, positive-drag branch samples.",
            shallow_sink_rate_mps=shallow,
        )

    roots = []
    for i, sample in enumerate(sweep.samples):
        if not _usable(sample):
            continue
        if sample.cl > 0 and abs(q_area * hypot(sample.cl, sample.cd) - weight) <= force_tol:
            alpha = sample.alpha_deg
            roots.append(GlideOperatingPoint(
                sample.cl, sample.cd, alpha if alpha is not None and isfinite(alpha) else None,
                sample.trim_status, (i, i), 0.0, "exact_sample",
            ))
        if i + 1 == len(sweep.samples) or not _usable(other := sweep.samples[i + 1]):
            continue
        if (sample.cl > 0 and sample.cl == other.cl and sample.cd == other.cd
                and abs(q_area * hypot(sample.cl, sample.cd) - weight) <= force_tol):
            return GlidePoint(
                speed, "ambiguous_equilibrium", False,
                "A constant-coefficient segment satisfies equilibrium within tolerance.",
                shallow_sink_rate_mps=shallow, root_count=None,
            )
        roots.extend(
            root for root in _segment_roots(
                sample, other, i, q_area, weight, force_tol, tolerances,
            ) if root.cl > 0 and root.cd > 0
        )
    if len(roots) != 1:
        status, detail = (
            ("ambiguous_equilibrium", "Multiple physical equilibria on the sampled branch.")
            if roots else ("no_equilibrium", "No equilibrium at or between adjacent valid samples.")
        )
        return GlidePoint(speed, status, False, detail,
                          shallow_sink_rate_mps=shallow, root_count=len(roots))

    root = roots[0]
    performance = calculate_performance(speed, q_area * root.cl, q_area * root.cd, weight)
    valid = (
        max(abs(performance.resultant_force_residual_n), abs(performance.lift_balance_residual_n),
            abs(performance.drag_balance_residual_n)) <= force_tol
        and abs(performance.sink_identity_residual_mps) <= speed * force_tol / weight
    )
    return GlidePoint(
        speed, "valid" if valid else "equilibrium_residual", valid,
        None if valid else "Force or sink identity residual exceeds tolerance.",
        root, performance, shallow, 1,
    )


def _optimum(points, metric, *, maximize):
    eligible = [(getattr(p.performance, metric), i) for i, p in enumerate(points)
                if p.equilibrium_valid]
    if not eligible:
        return None
    select = max if maximize else min
    value, i = select(eligible, key=lambda pair: pair[0])
    if i == 0 or i == len(points) - 1:
        coverage = "evaluated_grid_boundary"
    elif points[i - 1].equilibrium_valid and points[i + 1].equilibrium_valid:
        coverage = "bracketed"
    else:
        coverage = "adjacent_unavailable"
    ties = tuple(points[j].true_airspeed_mps for v, j in eligible if v == value)
    return SampledOptimum(points[i].true_airspeed_mps, value, coverage, ties)


def evaluate_glide(
    sweeps: Iterable[GlideSweep], inputs: GlideInputs,
    tolerances: GlideTolerances = GlideTolerances(),
) -> GlideEvaluation:
    """Evaluate every requested speed and locate sampled extrema."""
    ordered = sorted(sweeps, key=lambda sweep: sweep.true_airspeed_mps)
    if len({s.true_airspeed_mps for s in ordered}) != len(ordered):
        raise ValueError("Glide sweep speeds must be unique.")
    points = tuple(solve_glide_point(sweep, inputs, tolerances) for sweep in ordered)
    return GlideEvaluation(
        inputs, tolerances, points, _optimum(points, "glide_ratio", maximize=True),
        _optimum(points, "sink_rate_mps", maximize=False),
    )


def evaluate_aircraft_glide(
    configuration: str, aircraft: AircraftEvaluation, *, rho_kg_m3: float, g_mps2: float,
) -> dict[str, GlideEvaluation]:
    """Adapt existing flight results without invoking any aerodynamic solver."""
    results = {}
    area = aircraft.geometry.reference_area_m2
    for key, label, drag_column, drag_area in (
        ("wing_only", "Isolated wing", "CD", 0.0),
        ("estimated_aircraft", "Estimated aircraft", "CD_aircraft",
         aircraft.additional_drag_area_m2),
    ):
        inputs = GlideInputs(
            aircraft.mass_kg, area, rho_kg_m3, g_mps2, f"dbf.llt.{key}.v1", label,
            {
                "configuration": configuration,
                "mass_kg": "AircraftEvaluation.mass_kg (assumed total aircraft mass)",
                "reference_area_m2": "AircraftEvaluation.geometry.reference_area_m2",
                "rho_kg_m3": "initializations.rho for the standalone study",
                "g_mps2": "initializations.g for the standalone study",
                "velocity_and_coefficients": f"FlightEvaluation.sweep, CL and {drag_column}",
                "branch": "FlightEvaluation.polar membership in original sweep order",
                "additional_drag_area_m2": (
                    "Zero by definition of the isolated-wing reference" if key == "wing_only"
                    else "AircraftEvaluation.additional_drag_area_m2, applied in CD_aircraft"
                ),
            },
            (
                "Main-wing lift and untrimmed loading.",
                "Tail forces, wing-tail interaction, control authority and trim are unresolved.",
                "Fuselage, boom and stationary or windmilling propeller drag are unresolved.",
            ),
            drag_area,
        )
        sweeps = []
        for speed, flight in aircraft.flights.items():
            samples = ()
            detail = None
            if flight.sweep is None or flight.polar is None:
                detail = " ".join((flight.level_flight_status, *flight.diagnostics))
            else:
                table = flight.sweep
                supported = table.alpha_deg.isin(flight.polar.alpha_deg)
                valid = supported & table.valid.fillna(False) & table.converged.fillna(False)
                coefficients = table[["alpha_deg", "CL", drag_column]].to_numpy(
                    dtype=float, na_value=float("nan"),
                )
                samples = tuple(
                    GlideSample(cl, cd, alpha) if usable else None
                    for (alpha, cl, cd), usable in zip(coefficients.tolist(), valid)
                )
            point = flight.level_flight
            power = None
            if point is not None:
                power = point.aerodynamic_power_w if key == "estimated_aircraft" else (
                    0.5 * rho_kg_m3 * speed**3 * area * point.wing_cd
                )
            sweeps.append(GlideSweep(float(speed), samples, detail, power))
        results[key] = evaluate_glide(sweeps, inputs)
    return results
