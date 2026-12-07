"""Preliminary sizing of a symmetric, passive V-tail. See TAIL_MODEL.md."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field, fields
from math import cos, isfinite, pi, sin
from typing import Literal


@dataclass(frozen=True)
class InputReference:
    """Source or assumption register identifiers for a named input field."""

    field_name: str
    reference_ids: tuple[str, ...]


@dataclass(frozen=True, kw_only=True)
class TailSizingCase:
    """One explicit case in SI. All x positions use datum and are positive aft."""

    name: str
    datum: str
    provenance: tuple[InputReference, ...]
    wing_area_m2: float
    wing_span_m: float
    mac_m: float
    wing_lift_curve_slope_per_rad: float
    x_wing_ac_m: float
    x_cg_m: float
    x_tail_ac_m: float
    wing_cm_ac: float
    mass_kg: float
    tail_dihedral_rad: float
    tail_normal_force_slope_per_rad: float
    tail_dynamic_pressure_ratio: float
    downwash_gradient: float
    minimum_static_margin: float
    velocity_mps: float
    rho_kg_m3: float
    g_mps2: float

    def __post_init__(self) -> None:
        if not isinstance(self.datum, str) or not self.datum.strip():
            raise ValueError("datum must name a common longitudinal reference")
        if not isinstance(self.provenance, tuple):
            raise ValueError("provenance must be a tuple of InputReference entries")
        known = {item.name for item in fields(self)} - {"provenance"}
        seen = set()
        for entry in self.provenance:
            if not isinstance(entry, InputReference):
                raise ValueError("each provenance entry must be an InputReference")
            name, ids = entry.field_name, entry.reference_ids
            if name not in known:
                raise ValueError(f"unknown provenance field {name!r}")
            if name in seen:
                raise ValueError(f"duplicate provenance entry for {name}")
            if not isinstance(ids, tuple) or not ids or any(
                not isinstance(ref, str) or not ref.strip() for ref in ids
            ):
                raise ValueError(f"empty provenance identifier for {name}")
            if len({ref.strip() for ref in ids}) != len(ids):
                raise ValueError(f"duplicate provenance identifier for {name}")
            seen.add(name)
        missing = known - {"name", "datum"} - seen
        if missing:
            raise ValueError(f"missing provenance for {', '.join(sorted(missing))}")


@dataclass(frozen=True)
class RequiredTailForce:
    vertical_tail_force_n: float
    required_wing_lift_n: float
    tail_pitching_moment_about_cg_nm: float
    ac_to_ac_arm_m: float
    cg_to_tail_ac_arm_m: float


@dataclass(frozen=True)
class LongitudinalSizing:
    minimum_area_m2: float | None
    required_x_np_m: float
    achieved_x_np_m: float | None
    achieved_static_margin: float | None
    aircraft_lift_curve_slope_per_rad: float | None
    status: Literal["sized", "zero_area", "unattainable"]
    reason: str | None = None


@dataclass(frozen=True)
class EquivalentTail:
    physical_area_m2: float
    horizontal_area_m2: float
    vertical_area_m2: float
    tail_to_wing_area_ratio: float
    horizontal_volume_coefficient: float
    vertical_volume_coefficient: float


LIMITATIONS = (
    "Required tail force expresses equilibrium demand. Fixed-tail trim capability is unevaluated.",
    "Longitudinal stability uses small perturbations at fixed main-wing incidence.",
    "Fuselage, propulsion, drag-arm and intrinsic tail moments are omitted.",
    "Equivalent areas use ideal symmetric V-tail effectiveness without interference.",
)


@dataclass(frozen=True)
class TailSizingResult:
    case: TailSizingCase
    force: RequiredTailForce | None
    longitudinal: LongitudinalSizing | None
    equivalent: EquivalentTail | None
    status: Literal["calculated", "invalid_input", "unattainable"]
    issues: tuple[str, ...]
    limitations: tuple[str, ...] = field(init=False, default=LIMITATIONS)
    minimum_directional_area_m2: None = field(init=False, default=None)
    minimum_trim_force_area_m2: None = field(init=False, default=None)
    governing_minimum_area_m2: None = field(init=False, default=None)


@dataclass(frozen=True)
class TailSizingEnvelope:
    cases: tuple[TailSizingResult, ...]
    nominal_case: TailSizingResult
    minimum_signed_tail_force_n: float | None
    maximum_signed_tail_force_n: float | None
    maximum_absolute_tail_force_n: float | None
    maximum_absolute_force_case: TailSizingResult | None
    calculated_longitudinal_area_range_m2: tuple[float, float] | None
    largest_longitudinal_area_m2: float | None
    largest_longitudinal_area_case: TailSizingResult | None
    cases_with_issues: tuple[TailSizingResult, ...]
    unevaluated_requirements: tuple[str, ...] = field(
        init=False, default=("directional stability", "trim-force capability", "overall area"),
    )


def _finite(**values: float) -> None:
    for name, value in values.items():
        if not isfinite(value):
            raise ValueError(f"{name} must be finite")


def _positive(**values: float) -> None:
    _finite(**values)
    for name, value in values.items():
        if value <= 0.0:
            raise ValueError(f"{name} must be positive")


def _ac_to_ac_arm(case: TailSizingCase) -> float:
    _finite(x_wing_ac_m=case.x_wing_ac_m, x_tail_ac_m=case.x_tail_ac_m)
    arm = case.x_tail_ac_m - case.x_wing_ac_m
    if arm <= 0.0:
        raise ValueError("the tail AC must be aft of the wing AC")
    return arm


def _inclination_factors(dihedral_rad: float) -> tuple[float, float]:
    if not 0.0 <= dihedral_rad <= pi / 2:
        raise ValueError("tail_dihedral_rad must be between 0 and pi/2")
    if dihedral_rad == pi / 2:
        return 0.0, 1.0
    return cos(dihedral_rad)**2, sin(dihedral_rad)**2


def required_tail_force(case: TailSizingCase) -> RequiredTailForce:
    """Solve vertical force and pitch-moment equilibrium with positive lift up."""
    _positive(
        rho_kg_m3=case.rho_kg_m3, velocity_mps=case.velocity_mps,
        mass_kg=case.mass_kg, g_mps2=case.g_mps2,
        wing_area_m2=case.wing_area_m2, mac_m=case.mac_m,
    )
    _finite(x_cg_m=case.x_cg_m, wing_cm_ac=case.wing_cm_ac)
    arm = _ac_to_ac_arm(case)
    cg_arm = case.x_tail_ac_m - case.x_cg_m
    q = 0.5 * case.rho_kg_m3 * case.velocity_mps**2
    weight = case.mass_kg * case.g_mps2
    wing_moment = q * case.wing_area_m2 * case.mac_m * case.wing_cm_ac
    tail_lift = (wing_moment + weight * (case.x_cg_m - case.x_wing_ac_m)) / arm
    return RequiredTailForce(tail_lift, weight - tail_lift, -tail_lift * cg_arm, arm, cg_arm)


def estimate_downwash_gradient(
    wing_lift_curve_slope_per_rad: float, wing_aspect_ratio: float,
) -> float:
    """Estimate the elliptical-loading gradient, without using tail location.

    Raise ValueError if the estimate lies outside this model's [0, 1] domain.
    """
    _positive(
        wing_lift_curve_slope_per_rad=wing_lift_curve_slope_per_rad,
        wing_aspect_ratio=wing_aspect_ratio,
    )
    gradient = 2 * wing_lift_curve_slope_per_rad / (pi * wing_aspect_ratio)
    if gradient > 1.0:
        raise ValueError(f"elliptical downwash gradient {gradient:g} exceeds 1")
    return gradient


def size_tail_for_longitudinal_stability(case: TailSizingCase) -> LongitudinalSizing:
    """Find the smallest physical area for fixed-wing-incidence static margin."""
    _positive(
        wing_area_m2=case.wing_area_m2, mac_m=case.mac_m,
        wing_lift_curve_slope_per_rad=case.wing_lift_curve_slope_per_rad,
        tail_normal_force_slope_per_rad=case.tail_normal_force_slope_per_rad,
        tail_dynamic_pressure_ratio=case.tail_dynamic_pressure_ratio,
    )
    _finite(x_cg_m=case.x_cg_m, minimum_static_margin=case.minimum_static_margin)
    if not 0.0 <= case.downwash_gradient <= 1.0:
        raise ValueError("downwash_gradient must be between 0 and 1")
    if case.minimum_static_margin < 0.0:
        raise ValueError("minimum_static_margin must be nonnegative")
    _ac_to_ac_arm(case)
    horizontal_factor, _ = _inclination_factors(case.tail_dihedral_rad)
    efficiency = (
        case.tail_dynamic_pressure_ratio * case.tail_normal_force_slope_per_rad
        * horizontal_factor * (1.0 - case.downwash_gradient)
    )

    x_required = case.x_cg_m + case.minimum_static_margin * case.mac_m
    shift = x_required - case.x_wing_ac_m
    remaining_arm = case.x_tail_ac_m - x_required
    status: Literal["sized", "zero_area"]
    if shift <= 0.0:
        area = 0.0
        status = "zero_area"
    elif remaining_arm <= 0.0 or efficiency == 0.0:
        reason = (
            "required neutral point is at or aft of the tail AC"
            if remaining_arm <= 0.0 else "tail has zero longitudinal effectiveness"
        )
        return LongitudinalSizing(None, x_required, None, None, None, "unattainable", reason)
    else:
        area = (
            case.wing_area_m2 * case.wing_lift_curve_slope_per_rad * shift
            / (efficiency * remaining_arm)
        )
        status = "sized"

    # Independently evaluate the combined lift slope and its weighted AC.
    tail_slope = efficiency * area / case.wing_area_m2
    wing_slope = case.wing_lift_curve_slope_per_rad
    aircraft_slope = wing_slope + tail_slope
    x_np = (wing_slope * case.x_wing_ac_m + tail_slope * case.x_tail_ac_m) / aircraft_slope
    margin = (x_np - case.x_cg_m) / case.mac_m
    return LongitudinalSizing(area, x_required, x_np, margin, aircraft_slope, status)


def equivalent_tail_quantities(case: TailSizingCase, physical_area_m2: float) -> EquivalentTail:
    """Return aerodynamic equivalent areas and AC-to-AC volume coefficients."""
    _finite(physical_area_m2=physical_area_m2)
    if physical_area_m2 < 0.0:
        raise ValueError("physical_area_m2 must be nonnegative")
    _positive(wing_area_m2=case.wing_area_m2, wing_span_m=case.wing_span_m, mac_m=case.mac_m)
    arm = _ac_to_ac_arm(case)
    horizontal_factor, vertical_factor = _inclination_factors(case.tail_dihedral_rad)
    horizontal_area = physical_area_m2 * horizontal_factor
    vertical_area = physical_area_m2 * vertical_factor
    return EquivalentTail(
        physical_area_m2, horizontal_area, vertical_area, physical_area_m2 / case.wing_area_m2,
        horizontal_area * arm / (case.wing_area_m2 * case.mac_m),
        vertical_area * arm / (case.wing_area_m2 * case.wing_span_m),
    )


def evaluate_sizing_case(case: TailSizingCase) -> TailSizingResult:
    """Retain independently calculated requirements when another is invalid."""
    force = longitudinal = equivalent = None
    issues = []
    try:
        force = required_tail_force(case)
    except ValueError as exc:
        issues.append(f"Force equilibrium: {exc}")

    try:
        longitudinal = size_tail_for_longitudinal_stability(case)
        if longitudinal.minimum_area_m2 is not None:
            equivalent = equivalent_tail_quantities(case, longitudinal.minimum_area_m2)
    except ValueError as exc:
        issues.append(f"Longitudinal sizing or equivalent quantities: {exc}")

    status: Literal["calculated", "invalid_input", "unattainable"]
    status = "invalid_input" if issues else "calculated"
    if longitudinal is not None and longitudinal.reason is not None:
        if not issues:
            status = "unattainable"
        issues.append(longitudinal.reason)
    return TailSizingResult(case, force, longitudinal, equivalent, status, tuple(issues))


def evaluate_sizing_envelope(
    cases: Iterable[TailSizingCase], *, nominal_case_name: str,
) -> TailSizingEnvelope:
    """Summarize calculated requirements, retaining every case in input order."""
    inputs = tuple(cases)
    names = {case.name for case in inputs}
    if "" in names or len(names) != len(inputs):
        raise ValueError("case names must be nonempty and unique")
    if nominal_case_name not in names:
        raise ValueError("nominal_case_name must name an input case")

    results = tuple(evaluate_sizing_case(case) for case in inputs)
    nominal = next(result for result in results if result.case.name == nominal_case_name)
    forces = [(r.force.vertical_tail_force_n, r) for r in results if r.force is not None]
    areas = [
        (r.longitudinal.minimum_area_m2, r) for r in results
        if r.longitudinal is not None and r.longitudinal.minimum_area_m2 is not None
    ]
    max_force, force_case = max(forces, key=lambda pair: abs(pair[0]), default=(None, None))
    max_area, area_case = max(areas, key=lambda pair: pair[0], default=(None, None))
    area_range = (min(area for area, _ in areas), max_area) if max_area is not None else None
    return TailSizingEnvelope(
        results, nominal,
        min((force for force, _ in forces), default=None),
        max((force for force, _ in forces), default=None),
        abs(max_force) if max_force is not None else None, force_case,
        area_range, max_area, area_case, tuple(r for r in results if r.issues),
    )
