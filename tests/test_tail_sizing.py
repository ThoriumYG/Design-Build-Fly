"""Analytical fixture and edge cases for the Step 4A V-tail model."""

from dataclasses import replace
from math import cos, nan, pi, radians

import pytest

from aerodynamics.tail_sizing import (
    InputReference,
    TailSizingCase,
    equivalent_tail_quantities,
    estimate_downwash_gradient,
    evaluate_sizing_case,
    evaluate_sizing_envelope,
    required_tail_force,
    size_tail_for_longitudinal_stability,
)


@pytest.fixture
def nominal():
    area, span, mac, wing_slope = 0.2881, 2.0, 0.1584, 5.899
    wing_ac = 0.25 * mac
    sources = {
        "wing_area_m2": "I01",
        "wing_span_m": "I02",
        "mac_m": "I03",
        "wing_lift_curve_slope_per_rad": "I04",
        "x_wing_ac_m": "I05",
        "x_cg_m": "I06",
        "x_tail_ac_m": "I07",
        "wing_cm_ac": "I08",
        "mass_kg": "I09",
        "tail_dihedral_rad": "I10",
        "tail_normal_force_slope_per_rad": "I11",
        "tail_dynamic_pressure_ratio": "I12",
        "downwash_gradient": "I13",
        "minimum_static_margin": "I14",
        "velocity_mps": "I15",
        "rho_kg_m3": "I16",
        "g_mps2": "I17",
        "datum": "I18",
        "name": "I19",
    }
    return TailSizingCase(
        name="25% MAC",
        datum="analytical wing MAC leading edge",
        provenance=tuple(InputReference(key, (ref,)) for key, ref in sources.items()),
        wing_area_m2=area,
        wing_span_m=span,
        mac_m=mac,
        wing_lift_curve_slope_per_rad=wing_slope,
        x_wing_ac_m=wing_ac,
        x_cg_m=wing_ac,
        x_tail_ac_m=wing_ac + 0.72,
        wing_cm_ac=-0.05,
        mass_kg=2.2,
        tail_dihedral_rad=radians(44),
        tail_normal_force_slope_per_rad=4.0,
        tail_dynamic_pressure_ratio=0.90,
        downwash_gradient=estimate_downwash_gradient(wing_slope, span**2 / area),
        minimum_static_margin=0.18,
        velocity_mps=20.0,
        rho_kg_m3=1.225,
        g_mps2=9.81,
    )


@pytest.mark.parametrize(("cg_fraction", "force_n", "area_m2"), [
    (0.20, -1.01383, 0.036820),
    (0.25, -0.77643, 0.051566),
    (0.30, -0.53903, 0.066653),
])
def test_reference_cases_and_equilibrium(nominal, cg_fraction, force_n, area_m2):
    case = replace(nominal, x_cg_m=cg_fraction * nominal.mac_m)
    result = evaluate_sizing_case(case)
    assert result.case is case
    assert result.case.provenance == nominal.provenance
    assert result.status == "calculated"
    assert not result.issues
    force, longitudinal, equivalent = result.force, result.longitudinal, result.equivalent
    assert case.downwash_gradient == pytest.approx(0.270484, abs=1e-6)
    assert force.vertical_tail_force_n == pytest.approx(force_n, abs=1e-5)
    assert longitudinal.minimum_area_m2 == pytest.approx(area_m2, abs=1e-6)

    weight = case.mass_kg * case.g_mps2
    q = 0.5 * case.rho_kg_m3 * case.velocity_mps**2
    wing_moment_cg = (
        q * case.wing_area_m2 * case.mac_m * case.wing_cm_ac
        - force.required_wing_lift_n * (case.x_wing_ac_m - case.x_cg_m)
    )
    assert force.required_wing_lift_n + force.vertical_tail_force_n == pytest.approx(weight)
    assert force.tail_pitching_moment_about_cg_nm > 0.0
    assert wing_moment_cg + force.tail_pitching_moment_about_cg_nm == pytest.approx(0.0, abs=1e-14)
    assert force.ac_to_ac_arm_m == pytest.approx(0.72)
    assert force.cg_to_tail_ac_arm_m == pytest.approx(case.x_tail_ac_m - case.x_cg_m)

    # Check static margin independently using the slope of moment about CG.
    wing_slope = case.wing_lift_curve_slope_per_rad
    tail_slope = (
        case.tail_dynamic_pressure_ratio * case.tail_normal_force_slope_per_rad
        * (1 - case.downwash_gradient) * equivalent.horizontal_area_m2 / case.wing_area_m2
    )
    cm_alpha_cg = -(
        wing_slope * (case.x_wing_ac_m - case.x_cg_m)
        + tail_slope * (case.x_tail_ac_m - case.x_cg_m)
    ) / case.mac_m
    assert -cm_alpha_cg / (wing_slope + tail_slope) == pytest.approx(case.minimum_static_margin)
    assert longitudinal.aircraft_lift_curve_slope_per_rad == pytest.approx(wing_slope + tail_slope)
    assert longitudinal.achieved_static_margin == pytest.approx(case.minimum_static_margin)
    assert longitudinal.achieved_x_np_m == pytest.approx(case.x_cg_m + 0.18 * case.mac_m)
    assert equivalent.horizontal_area_m2 == pytest.approx(area_m2 * cos(radians(44))**2, abs=1e-6)
    assert equivalent.horizontal_area_m2 + equivalent.vertical_area_m2 == pytest.approx(
        longitudinal.minimum_area_m2,
    )
    assert equivalent.tail_to_wing_area_ratio == pytest.approx(
        longitudinal.minimum_area_m2 / case.wing_area_m2,
    )
    assert equivalent.horizontal_volume_coefficient == pytest.approx(
        equivalent.horizontal_area_m2 * 0.72 / (case.wing_area_m2 * case.mac_m),
    )
    assert equivalent.vertical_volume_coefficient == pytest.approx(
        equivalent.vertical_area_m2 * 0.72 / (case.wing_area_m2 * case.wing_span_m),
    )
    assert result.minimum_directional_area_m2 is None
    assert result.minimum_trim_force_area_m2 is None
    assert result.governing_minimum_area_m2 is None


def test_sensitivity_and_datum_translation(nominal):
    baseline = size_tail_for_longitudinal_stability(nominal).minimum_area_m2
    for changed in (
        replace(nominal, x_cg_m=nominal.x_cg_m + 0.01),
        replace(nominal, tail_dihedral_rad=radians(55)),
        replace(nominal, tail_dynamic_pressure_ratio=0.8),
        replace(nominal, downwash_gradient=0.4),
    ):
        assert size_tail_for_longitudinal_stability(changed).minimum_area_m2 > baseline
    longer = replace(nominal, x_tail_ac_m=nominal.x_tail_ac_m + 0.1)
    assert size_tail_for_longitudinal_stability(longer).minimum_area_m2 < baseline
    assert abs(required_tail_force(longer).vertical_tail_force_n) < abs(
        required_tail_force(nominal).vertical_tail_force_n,
    )
    shifted = replace(
        nominal, datum="translated analytical datum", x_wing_ac_m=nominal.x_wing_ac_m + 1,
        x_cg_m=nominal.x_cg_m + 1, x_tail_ac_m=nominal.x_tail_ac_m + 1,
    )
    assert required_tail_force(shifted).vertical_tail_force_n == pytest.approx(
        required_tail_force(nominal).vertical_tail_force_n,
    )
    assert size_tail_for_longitudinal_stability(shifted).minimum_area_m2 == pytest.approx(baseline)
    assert required_tail_force(replace(nominal, wing_cm_ac=0.05)).vertical_tail_force_n > 0.0


def test_zero_longitudinal_area_and_dihedral_endpoints(nominal):
    result = evaluate_sizing_case(replace(nominal, x_cg_m=0.0, tail_dihedral_rad=pi / 2))
    assert result.longitudinal.status == "zero_area"
    assert result.longitudinal.minimum_area_m2 == 0.0
    assert result.longitudinal.achieved_x_np_m == pytest.approx(nominal.x_wing_ac_m)
    assert result.longitudinal.achieved_static_margin > nominal.minimum_static_margin
    assert result.equivalent.physical_area_m2 == 0.0
    assert result.force.vertical_tail_force_n != 0.0
    for angle, expected in ((0.0, (0.1, 0.0)), (pi / 2, (0.0, 0.1))):
        equiv = equivalent_tail_quantities(replace(nominal, tail_dihedral_rad=angle), 0.1)
        assert (equiv.horizontal_area_m2, equiv.vertical_area_m2) == expected


@pytest.mark.parametrize("changes", [
    {"tail_dihedral_rad": pi / 2},
    {"downwash_gradient": 1.0},
    {"x_tail_ac_m": 0.068112},  # Required NP, 0.0396 + 0.18 * 0.1584.
    {"x_tail_ac_m": 0.060},
])
def test_unattainable_target_retains_force(nominal, changes):
    result = evaluate_sizing_case(replace(nominal, **changes))
    assert result.status == "unattainable"
    assert result.force is not None
    assert result.longitudinal.minimum_area_m2 is None
    assert result.longitudinal.achieved_static_margin is None
    assert result.equivalent is None
    assert result.issues


@pytest.mark.parametrize(("function", "changes"), [
    (required_tail_force, {"mass_kg": 0.0}),
    (required_tail_force, {"rho_kg_m3": nan}),
    (required_tail_force, {"velocity_mps": -1.0}),
    (required_tail_force, {"x_tail_ac_m": 0.0}),
    (size_tail_for_longitudinal_stability, {"mac_m": 0.0}),
    (size_tail_for_longitudinal_stability, {"tail_dihedral_rad": -0.1}),
    (size_tail_for_longitudinal_stability, {"tail_dynamic_pressure_ratio": 0.0}),
    (size_tail_for_longitudinal_stability, {"minimum_static_margin": -0.1}),
    (size_tail_for_longitudinal_stability, {"downwash_gradient": 1.1}),
])
def test_invalid_inputs_raise(nominal, function, changes):
    with pytest.raises(ValueError):
        function(replace(nominal, **changes))


def test_invalid_downwash_and_equivalent_area(nominal):
    with pytest.raises(ValueError, match="exceeds 1"):
        estimate_downwash_gradient(6.0, 1.0)
    with pytest.raises(ValueError, match="positive"):
        estimate_downwash_gradient(6.0, 0.0)
    with pytest.raises(ValueError, match="nonnegative"):
        equivalent_tail_quantities(nominal, -0.1)


def test_envelope_reports_extrema_and_independent_requirements(nominal):
    forward = replace(nominal, name="20% MAC", x_cg_m=0.20 * nominal.mac_m)
    aft = replace(nominal, name="30% MAC", x_cg_m=0.30 * nominal.mac_m)
    missing_force = replace(nominal, name="invalid velocity", velocity_mps=0.0)
    missing_area = replace(nominal, name="invalid downwash", downwash_gradient=1.1)
    cases = (forward, nominal, aft, missing_force, missing_area)
    envelope = evaluate_sizing_envelope(iter(cases), nominal_case_name=nominal.name)
    assert tuple(r.case for r in envelope.cases) == cases
    assert envelope.nominal_case.case is nominal
    assert envelope.minimum_signed_tail_force_n == pytest.approx(-1.0138315)
    assert envelope.maximum_signed_tail_force_n == pytest.approx(-0.5390275)
    assert envelope.maximum_absolute_tail_force_n == pytest.approx(1.0138315)
    assert envelope.maximum_absolute_force_case.case is forward
    assert envelope.calculated_longitudinal_area_range_m2 == pytest.approx(
        (0.036820, 0.066653), abs=1e-6,
    )
    assert envelope.largest_longitudinal_area_m2 == pytest.approx(0.066653, abs=1e-6)
    assert envelope.largest_longitudinal_area_case.case is aft
    assert tuple(r.case for r in envelope.cases_with_issues) == (missing_force, missing_area)
    no_force, no_area = envelope.cases_with_issues
    assert no_force.force is None and no_force.longitudinal.minimum_area_m2 is not None
    assert no_area.force is not None and no_area.longitudinal is None
    assert len(envelope.unevaluated_requirements) == 3


def test_envelope_all_invalid_and_nominal_selection(nominal):
    invalid = replace(nominal, velocity_mps=-1, downwash_gradient=nan)
    envelope = evaluate_sizing_envelope([invalid], nominal_case_name=invalid.name)
    assert envelope.nominal_case.status == "invalid_input"
    assert envelope.minimum_signed_tail_force_n is None
    assert envelope.maximum_absolute_force_case is None
    assert envelope.calculated_longitudinal_area_range_m2 is None
    assert envelope.largest_longitudinal_area_case is None
    with pytest.raises(ValueError, match="unique"):
        evaluate_sizing_envelope([nominal, nominal], nominal_case_name=nominal.name)
    with pytest.raises(ValueError, match="nominal_case_name"):
        evaluate_sizing_envelope([], nominal_case_name=nominal.name)
