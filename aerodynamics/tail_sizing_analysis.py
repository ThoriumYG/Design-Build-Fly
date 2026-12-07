"""Fit configuration-specific wing data and run independent V-tail sensitivities."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import isfinite, radians
from typing import TYPE_CHECKING

import numpy as np

import initializations as init
from aerodynamics.tail_sizing import (
    InputReference,
    TailSizingCase,
    TailSizingEnvelope,
    TailSizingResult,
    estimate_downwash_gradient,
    evaluate_sizing_envelope,
)

if TYPE_CHECKING:
    import pandas as pd

    from aerodynamics.aircraft_analysis import AircraftEvaluation


FIT_WINDOW_DEG = (-2.0, 6.0)
MIN_FIT_SAMPLES = 5
MIN_FIT_SPAN_DEG = 4.0
MIN_FIT_R_SQUARED = 0.98

SENSITIVITIES = (
    ("cg_percent_mac", "CG position [% MAC]"),
    ("tail_arm_m", "Wing AC to tail AC [m]"),
    ("tail_dihedral_deg", "V-tail dihedral [deg]"),
    ("tail_normal_force_slope_per_rad", "Tail normal-force slope [rad^-1]"),
)


@dataclass(frozen=True, kw_only=True)
class TailStudySettings:
    """Editable inputs in engineering display units. Positions are from datum."""

    datum: str
    cg_percent_mac: float
    wing_ac_percent_mac: float
    tail_arm_m: float
    tail_dihedral_deg: float
    tail_normal_force_slope_per_rad: float
    tail_dynamic_pressure_ratio: float
    wing_cm_ac: float
    minimum_static_margin: float
    sizing_velocity_mps: float
    cg_percent_mac_range: tuple[float, float]
    tail_arm_m_range: tuple[float, float]
    tail_dihedral_deg_range: tuple[float, float]
    tail_normal_force_slope_per_rad_range: tuple[float, float]
    sensitivity_points: int
    provenance_overrides: dict[str, TailAssumptionSource] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not isinstance(self.datum, str) or not self.datum.strip():
            raise ValueError("tail study datum must name a common longitudinal reference")
        if not isfinite(self.sizing_velocity_mps) or self.sizing_velocity_mps <= 0.0:
            raise ValueError("sizing_velocity_mps must be finite and positive")
        for field in ("wing_ac_percent_mac", "tail_dynamic_pressure_ratio",
                      "wing_cm_ac", "minimum_static_margin"):
            if not isfinite(getattr(self, field)):
                raise ValueError(f"{field} must be finite")
        if type(self.sensitivity_points) is not int or self.sensitivity_points < 2:
            raise ValueError("sensitivity_points must be an integer of at least two")
        for field, _ in SENSITIVITIES:
            lo, hi = getattr(self, f"{field}_range")
            if not all(isfinite(v) for v in (lo, hi, getattr(self, field))) or lo > hi:
                raise ValueError(f"{field} needs a finite nominal value and ordered finite bounds")
        for name, source in self.provenance_overrides.items():
            if name not in ASSUMPTION_REFERENCES:
                raise ValueError(f"unknown tail provenance override field {name!r}")
            if not isinstance(source, TailAssumptionSource):
                raise ValueError(f"provenance override for {name} must be a TailAssumptionSource")


@dataclass(frozen=True)
class TailAssumptionSource:
    reference_id: str
    source: str
    justification: str

    def __post_init__(self) -> None:
        for value in (self.reference_id, self.source, self.justification):
            if not isinstance(value, str) or not value.strip():
                raise ValueError("tail assumption reference ID, source and justification are required")


ASSUMPTION_REFERENCES = {
    "cg_percent_mac": ("I06",),
    "wing_ac_percent_mac": ("I05",),
    "tail_arm_m": ("I07", "P06"),
    "tail_dihedral_deg": ("I10", "P06"),
    "tail_normal_force_slope_per_rad": ("I11",),
    "tail_dynamic_pressure_ratio": ("I12",),
    "wing_cm_ac": ("I08",),
    "minimum_static_margin": ("I14",),
    "sizing_velocity_mps": (),
    "datum": ("I18",),
    **{f"{name}_range": ("B04",) for name, _ in SENSITIVITIES},
}


@dataclass(frozen=True)
class LiftCurveFit:
    requested_interval_deg: tuple[float, float]
    actual_interval_deg: tuple[float, float] | None
    sample_count: int
    samples_alpha_deg_cl: tuple[tuple[float, float], ...]
    slope_per_rad: float | None = None
    intercept_cl: float | None = None
    r_squared: float | None = None
    issue: str | None = None
    minimum_sample_count: int = MIN_FIT_SAMPLES
    minimum_span_deg: float = MIN_FIT_SPAN_DEG
    minimum_r_squared: float = MIN_FIT_R_SQUARED


@dataclass(frozen=True)
class TailWingInputs:
    wing_area_m2: float
    wing_span_m: float
    mac_m: float
    aspect_ratio: float
    mass_kg: float
    velocity_mps: float


@dataclass(frozen=True)
class TailSensitivity:
    parameter: str
    sample_values: tuple[float, ...]
    envelope: TailSizingEnvelope
    wing_lift_checks: dict[str, WingLiftFeasibility] = field(default_factory=dict)


@dataclass(frozen=True)
class WingLiftFeasibility:
    required_cl: float | None
    status: str


@dataclass(frozen=True)
class TailStudyResult:
    configuration: str
    settings: TailStudySettings
    wing: TailWingInputs
    source_register: dict[str, str]
    fit: LiftCurveFit | None
    nominal: TailSizingResult | None
    sensitivities: dict[str, TailSensitivity]
    issue: str | None = None
    sampled_wing_cl_range: tuple[float, float] | None = None
    nominal_wing_lift: WingLiftFeasibility = WingLiftFeasibility(
        None, "aerodynamic_data_unavailable",
    )


def _valid_lift_samples(sweep: pd.DataFrame):
    return (
        sweep.valid.fillna(False) & sweep.converged.fillna(False)
        & np.isfinite(sweep.alpha_deg) & np.isfinite(sweep.CL)
    )


def _sampled_cl_range(sweep: pd.DataFrame) -> tuple[float, float] | None:
    if not {"valid", "converged", "alpha_deg", "CL"}.issubset(sweep.columns):
        return None
    cl = sweep.loc[_valid_lift_samples(sweep), "CL"]
    return None if cl.empty else (float(cl.min()), float(cl.max()))


def check_wing_lift(
    result: TailSizingResult | None, sampled_cl_range: tuple[float, float] | None,
) -> WingLiftFeasibility:
    """Compare equilibrium wing lift demand with sampled bounds, independently of sizing."""
    required_cl = None
    if result is not None and result.force is not None:
        case = result.case
        q = 0.5 * case.rho_kg_m3 * case.velocity_mps**2
        normalization = q * case.wing_area_m2
        if isfinite(normalization) and normalization > 0.0:
            cl = result.force.required_wing_lift_n / normalization
            required_cl = cl if isfinite(cl) else None
    if sampled_cl_range is None:
        status = "aerodynamic_data_unavailable"
    elif required_cl is None:
        status = "required_wing_lift_unavailable"
    elif required_cl < sampled_cl_range[0]:
        status = "below_sampled_range"
    elif required_cl > sampled_cl_range[1]:
        status = "above_sampled_range"
    else:
        status = "within_sampled_range"
    return WingLiftFeasibility(required_cl, status)


def fit_wing_lift_curve(sweep: pd.DataFrame) -> LiftCurveFit:
    """Fit CL against radians over finite, valid and converged LLT samples."""
    if not {"valid", "converged", "alpha_deg", "CL"}.issubset(sweep.columns):
        return LiftCurveFit(FIT_WINDOW_DEG, None, 0, (), issue="Required LLT columns are missing.")
    lo, hi = FIT_WINDOW_DEG
    mask = _valid_lift_samples(sweep) & sweep.alpha_deg.between(lo, hi)
    samples = sweep.loc[mask, ["alpha_deg", "CL"]].sort_values("alpha_deg")
    alpha, cl = samples.to_numpy(dtype=float).T
    interval = (float(alpha[0]), float(alpha[-1])) if len(alpha) else None
    fit = LiftCurveFit(
        FIT_WINDOW_DEG, interval, len(alpha),
        tuple(zip(alpha.tolist(), cl.tolist())),
    )
    if samples.alpha_deg.nunique() != fit.sample_count:
        return replace(fit, issue="Duplicate alpha samples in the linear fitting window.")
    if interval is None or fit.sample_count < MIN_FIT_SAMPLES:
        return replace(fit, issue=f"Lift-curve fit needs at least {MIN_FIT_SAMPLES} valid samples.")
    if interval[1] - interval[0] < MIN_FIT_SPAN_DEG:
        return replace(fit, issue=f"Lift-curve fit needs at least {MIN_FIT_SPAN_DEG:g} deg coverage.")

    angle_rad = np.deg2rad(alpha)
    slope, intercept = np.polyfit(angle_rad, cl, 1)
    total = np.sum((cl - cl.mean())**2)
    residual = np.sum((cl - (slope * angle_rad + intercept))**2)
    r_squared = float(1.0 - residual / total) if total > 0 and isfinite(total) else None
    if r_squared is not None and not isfinite(r_squared):
        r_squared = None
    issue = None
    if not isfinite(slope) or slope <= 0 or r_squared is None or r_squared < MIN_FIT_R_SQUARED:
        issue = f"Lift-curve fit needs a positive slope and R^2 of at least {MIN_FIT_R_SQUARED:g}."
    return replace(
        fit, slope_per_rad=float(slope) if isfinite(slope) else None,
        intercept_cl=float(intercept) if isfinite(intercept) else None,
        r_squared=r_squared, issue=issue,
    )


def _override_reference(name: str, source: TailAssumptionSource) -> str:
    return f"override:{name}:{source.reference_id.strip()}"


def _case_provenance(settings: TailStudySettings, varied: str | None = None):
    def refs(name):
        if name == varied:
            range_name = f"{name}_range"
            source = settings.provenance_overrides.get(range_name)
            if source is not None:
                return ("B04", _override_reference(range_name, source))
            return (*ASSUMPTION_REFERENCES[name], "B04")
        source = settings.provenance_overrides.get(name)
        return (_override_reference(name, source),) if source else ASSUMPTION_REFERENCES[name]

    return tuple(InputReference(key, ids) for key, ids in {
        "wing_area_m2": ("B01",),
        "wing_span_m": ("B01",),
        "mac_m": ("B01",),
        "wing_lift_curve_slope_per_rad": ("B02",),
        "x_wing_ac_m": ("B01", "B03", *refs("wing_ac_percent_mac")),
        "x_cg_m": ("B01", "B03", *refs("cg_percent_mac")),
        "x_tail_ac_m": ("B01", "B03", *refs("wing_ac_percent_mac"), *refs("tail_arm_m")),
        "wing_cm_ac": ("B03", *refs("wing_cm_ac")),
        "mass_kg": ("B01", "I09"),
        "tail_dihedral_rad": ("B03", *refs("tail_dihedral_deg")),
        "tail_normal_force_slope_per_rad": ("B03", *refs("tail_normal_force_slope_per_rad")),
        "tail_dynamic_pressure_ratio": ("B03", *refs("tail_dynamic_pressure_ratio")),
        "downwash_gradient": ("B01", "B02", "T01", "I13"),
        "minimum_static_margin": ("B03", *refs("minimum_static_margin")),
        "velocity_mps": ("B01", "B03", *refs("sizing_velocity_mps")),
        "rho_kg_m3": ("P03", "I16"),
        "g_mps2": ("P03", "I17"),
        "datum": ("B03", *refs("datum")),
    }.items())


def _case_inputs(
    wing: TailWingInputs, settings: TailStudySettings, slope_per_rad: float, downwash: float,
) -> TailSizingCase:
    mac = wing.mac_m
    wing_ac = settings.wing_ac_percent_mac / 100 * mac
    return TailSizingCase(
        name="nominal", datum=settings.datum,
        provenance=_case_provenance(settings),
        wing_area_m2=wing.wing_area_m2, wing_span_m=wing.wing_span_m, mac_m=mac,
        wing_lift_curve_slope_per_rad=slope_per_rad, downwash_gradient=downwash,
        mass_kg=wing.mass_kg, velocity_mps=wing.velocity_mps,
        rho_kg_m3=init.rho, g_mps2=init.g,
        x_wing_ac_m=wing_ac, x_cg_m=settings.cg_percent_mac / 100 * mac,
        x_tail_ac_m=wing_ac + settings.tail_arm_m, wing_cm_ac=settings.wing_cm_ac,
        tail_dihedral_rad=radians(settings.tail_dihedral_deg),
        tail_normal_force_slope_per_rad=settings.tail_normal_force_slope_per_rad,
        tail_dynamic_pressure_ratio=settings.tail_dynamic_pressure_ratio,
        minimum_static_margin=settings.minimum_static_margin,
    )


def _sensitivity(
    parameter: str, settings: TailStudySettings, nominal: TailSizingCase,
    sampled_cl_range: tuple[float, float] | None,
) -> TailSensitivity:
    nominal_value = getattr(settings, parameter)
    lo, hi = getattr(settings, f"{parameter}_range")
    grid = tuple(sorted({
        nominal_value, *np.linspace(lo, hi, settings.sensitivity_points).tolist(),
    }))
    updates = {
        "cg_percent_mac": ("x_cg_m", lambda v: v / 100 * nominal.mac_m),
        "tail_arm_m": ("x_tail_ac_m", lambda v: nominal.x_wing_ac_m + v),
        "tail_dihedral_deg": ("tail_dihedral_rad", radians),
        "tail_normal_force_slope_per_rad": ("tail_normal_force_slope_per_rad", float),
    }
    field, convert = updates[parameter]
    provenance = _case_provenance(settings, varied=parameter)
    cases = (
        nominal if value == nominal_value else
        replace(nominal, name=f"{parameter}={value!r}", provenance=provenance,
                **{field: convert(value)})
        for value in grid
    )
    envelope = evaluate_sizing_envelope(cases, nominal_case_name=nominal.name)
    return TailSensitivity(
        parameter, grid, envelope,
        {result.case.name: check_wing_lift(result, sampled_cl_range) for result in envelope.cases},
    )


def evaluate_tail_study(
    configuration: str, aircraft: AircraftEvaluation, settings: TailStudySettings,
) -> TailStudyResult:
    """Use only the requested flight sweep and preserve failed-study diagnostics."""
    v = settings.sizing_velocity_mps
    geom = aircraft.geometry
    wing = TailWingInputs(
        geom.reference_area_m2, geom.span_m, geom.mac_m, geom.aspect_ratio, aircraft.mass_kg, v,
    )
    context = f"{configuration!r} at {v:g} m/s"
    sources = {
        "B01": f"{context}. AircraftEvaluation.geometry and assumed mass. Uses the "
               "exact flight key when available and the stored LLT reference area, span, MAC and AR.",
        "B02": f"{context}. FlightEvaluation.sweep CL fitted against radians with ordinary "
               "least squares over the exported, valid, converged samples.",
        "B03": f"{context}. Resolved editable assumptions and one-parameter grids from the "
               "exported settings, including any configuration override. See TAIL_MODEL.md.",
        "B04": "Exploratory one-parameter grid in the resolved settings. "
               "The nominal source does not establish a validated range.",
        "P06": "Project OpenSCAD screenshot dated 2026-12-05, CAD revision unknown. "
               "The project brief reports 44 deg and 747 mm. These are provisional CAD inputs.",
    }
    sources.update({
        _override_reference(name, source): f"{source.source}. Justification: {source.justification}"
        for name, source in settings.provenance_overrides.items()
    })
    result = TailStudyResult(configuration, settings, wing, sources, None, None, {})
    flight = aircraft.flights.get(v)
    if flight is None:
        return replace(result, issue=f"No aerodynamic evaluation at the sizing speed {v:g} m/s.")
    if flight.sweep is None:
        detail = " ".join((flight.level_flight_status, *flight.diagnostics))
        return replace(result, issue=f"No usable LLT sweep at {v:g} m/s. {detail}")
    fit = fit_wing_lift_curve(flight.sweep)
    sampled_cl_range = _sampled_cl_range(flight.sweep)
    result = replace(
        result, fit=fit, issue=fit.issue, sampled_wing_cl_range=sampled_cl_range,
        nominal_wing_lift=check_wing_lift(None, sampled_cl_range),
    )
    if fit.issue is not None:
        return result
    assert fit.slope_per_rad is not None  # An accepted fit always carries its slope.
    try:
        downwash = estimate_downwash_gradient(fit.slope_per_rad, wing.aspect_ratio)
    except ValueError as exc:
        return replace(result, issue=f"Downwash estimate unavailable. {exc}")

    nominal = _case_inputs(wing, settings, fit.slope_per_rad, downwash)
    sensitivities = {
        parameter: _sensitivity(parameter, settings, nominal, sampled_cl_range)
        for parameter, _ in SENSITIVITIES
    }
    cg_study = sensitivities["cg_percent_mac"]
    return replace(
        result, nominal=cg_study.envelope.nominal_case, sensitivities=sensitivities,
        nominal_wing_lift=cg_study.wing_lift_checks[nominal.name],
    )
