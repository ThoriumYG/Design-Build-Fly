"""Step 4B integration tests with an explicit synthetic LLT sweep."""

import json
from dataclasses import fields, replace
from math import radians

import numpy as np
import pandas as pd
import pytest

import main_aerodynamics as cli
from aerodynamics.aircraft_analysis import (
    AircraftEvaluation,
    FlightEvaluation,
    StallEstimate,
    WingGeometry,
)
from aerodynamics.tail_sizing import InputReference, TailSizingCase
from aerodynamics.tail_sizing_analysis import (
    TailAssumptionSource,
    check_wing_lift,
    evaluate_tail_study,
    fit_wing_lift_curve,
)


@pytest.fixture
def settings():
    return cli.TAIL_STUDY_SETTINGS


@pytest.fixture
def aircraft(settings):
    alpha = np.arange(-3, 8, dtype=float)
    sweep = pd.DataFrame({
        "alpha_deg": alpha, "CL": 0.1 + 5.7 * np.deg2rad(alpha), "Cm": 0.42,
        "valid": True, "converged": True,
    })
    sweep.loc[sweep.alpha_deg == -2, ["valid", "CL"]] = [False, 99.0]
    sweep.loc[sweep.alpha_deg == 6, ["converged", "CL"]] = [False, 99.0]
    v = settings.sizing_velocity_mps
    flight = FlightEvaluation(v, 0.3, sweep, None, None, None, "test", ())
    return AircraftEvaluation(
        WingGeometry(1.9, 0.29, 1.9**2 / 0.29, 0.157), 2.4, 0.0, 0.0,
        {v: flight}, StallEstimate(None, "unavailable", ()),
    )


def test_mapping_and_fit_use_selected_configuration_and_radians(aircraft, settings):
    study = evaluate_tail_study("reference", aircraft, settings)
    assert study.issue is None
    fit = study.fit
    assert fit.requested_interval_deg == (-2, 6)
    assert fit.actual_interval_deg == (-1, 5)
    assert fit.sample_count == 7
    assert fit.slope_per_rad == pytest.approx(5.7)
    assert fit.intercept_cl == pytest.approx(0.1)
    assert fit.r_squared == pytest.approx(1.0)
    case = study.nominal.case
    g = aircraft.geometry
    assert (case.wing_area_m2, case.wing_span_m, case.mac_m) == (
        g.reference_area_m2, g.span_m, g.mac_m,
    )
    assert case.mass_kg == aircraft.mass_kg
    assert case.velocity_mps == settings.sizing_velocity_mps
    assert case.x_cg_m == g.mac_m * settings.cg_percent_mac / 100
    assert case.x_wing_ac_m == g.mac_m * settings.wing_ac_percent_mac / 100
    assert case.x_tail_ac_m == pytest.approx(case.x_wing_ac_m + settings.tail_arm_m)
    assert case.tail_dihedral_rad == radians(settings.tail_dihedral_deg)
    assert case.wing_cm_ac == settings.wing_cm_ac
    assert case.downwash_gradient == pytest.approx(2 * 5.7 / (np.pi * g.aspect_ratio))
    assert "'reference' at 20 m/s" in study.source_register["B02"]
    assert study.nominal.governing_minimum_area_m2 is None


def test_missing_speed_and_sweep(aircraft, settings):
    missing = evaluate_tail_study("test", aircraft, replace(settings, sizing_velocity_mps=22))
    assert missing.nominal is None and missing.fit is None and not missing.sensitivities
    assert "22 m/s" in missing.issue
    assert missing.nominal_wing_lift.status == "aerodynamic_data_unavailable"
    v, flight = next(iter(aircraft.flights.items()))
    empty = replace(flight, sweep=None, diagnostics=("Failed polar generation.",))
    missing = evaluate_tail_study("test", replace(aircraft, flights={v: empty}), settings)
    assert missing.nominal is None and "Failed polar generation" in missing.issue
    assert missing.nominal_wing_lift.status == "aerodynamic_data_unavailable"


def test_invalid_fit_quality_is_reported_without_fallback(aircraft, settings):
    v, flight = next(iter(aircraft.flights.items()))
    sweep = flight.sweep.copy()
    assert fit_wing_lift_curve(sweep.iloc[:3]).issue
    assert fit_wing_lift_curve(pd.DataFrame()).issue
    noisy = sweep.assign(CL=np.arange(len(sweep)) % 2)
    poor = fit_wing_lift_curve(noisy)
    assert poor.r_squared < poor.minimum_r_squared
    bad = replace(aircraft, flights={v: replace(flight, sweep=noisy)})
    result = evaluate_tail_study("test", bad, settings)
    assert result.nominal is None and result.issue == poor.issue
    assert result.fit.r_squared == poor.r_squared
    steep = sweep.assign(CL=np.deg2rad(sweep.alpha_deg) * 40)
    bad = replace(aircraft, flights={v: replace(flight, sweep=steep)})
    result = evaluate_tail_study("test", bad, settings)
    assert result.nominal is None and "Downwash estimate unavailable" in result.issue


def test_provenance_requires_every_numerical_input(aircraft, settings):
    case = evaluate_tail_study("test", aircraft, settings).nominal.case
    numerical = {f.name for f in fields(TailSizingCase)} - {"name", "datum", "provenance"}
    assert numerical <= {item.field_name for item in case.provenance}
    entry, *rest = case.provenance
    with pytest.raises(ValueError, match="datum"):
        replace(case, datum="  ")
    with pytest.raises(ValueError, match="missing provenance"):
        replace(case, provenance=tuple(rest))
    with pytest.raises(ValueError, match="empty provenance"):
        replace(case, provenance=(InputReference(entry.field_name, (" ",)), *rest))
    with pytest.raises(ValueError, match="duplicate provenance entry"):
        replace(case, provenance=(*case.provenance, entry))
    with pytest.raises(ValueError, match="duplicate provenance identifier"):
        replace(case, provenance=(InputReference(entry.field_name, ("B01", "B01")), *rest))


def test_sensitivity_varies_only_one_input(aircraft, settings):
    study = evaluate_tail_study("test", aircraft, settings)
    expected = {
        "cg_percent_mac": ("x_cg_m", True),
        "tail_arm_m": ("x_tail_ac_m", False),
        "tail_dihedral_deg": ("tail_dihedral_rad", True),
        "tail_normal_force_slope_per_rad": ("tail_normal_force_slope_per_rad", False),
    }
    for parameter, (field, increasing) in expected.items():
        series = study.sensitivities[parameter]
        assert series.envelope.nominal_case == study.nominal
        first, *_, last = series.envelope.cases
        for result in series.envelope.cases:
            restored = replace(
                result.case, name="nominal", provenance=study.nominal.case.provenance,
                **{field: getattr(study.nominal.case, field)},
            )
            assert restored == study.nominal.case
        area_change = last.longitudinal.minimum_area_m2 - first.longitudinal.minimum_area_m2
        assert (area_change > 0) == increasing
    for parameter in ("cg_percent_mac", "tail_arm_m"):
        env = study.sensitivities[parameter].envelope
        assert env.minimum_signed_tail_force_n < env.maximum_signed_tail_force_n < 0


def test_wing_lift_check_keeps_sizing_when_demand_exceeds_samples(aircraft, settings):
    normal = evaluate_tail_study("reference", aircraft, settings)
    sample_min = 0.1 + 5.7 * radians(-3)
    sample_max = 0.1 + 5.7 * radians(7)
    assert normal.sampled_wing_cl_range == pytest.approx((sample_min, sample_max))
    assert normal.nominal_wing_lift.status == "within_sampled_range"
    heavy = evaluate_tail_study("heavy", replace(aircraft, mass_kg=10), settings)
    assert heavy.nominal.status == "calculated"
    assert heavy.nominal.longitudinal.minimum_area_m2 is not None
    nominal = heavy.nominal
    case = nominal.case
    q = 0.5 * case.rho_kg_m3 * case.velocity_mps**2
    required = nominal.force.required_wing_lift_n / (q * case.wing_area_m2)
    assert heavy.nominal_wing_lift.required_cl == pytest.approx(required)
    assert heavy.nominal_wing_lift.status == "above_sampled_range"
    for sensitivity in heavy.sensitivities.values():
        assert len(sensitivity.wing_lift_checks) == len(sensitivity.envelope.cases)
        assert all(check.status == "above_sampled_range"
                   for check in sensitivity.wing_lift_checks.values())
    assert check_wing_lift(nominal, (required + 1, required + 2)).status == "below_sampled_range"
    assert check_wing_lift(nominal, (0, required)).status == "within_sampled_range"
    missing = check_wing_lift(nominal, None)
    assert missing.status == "aerodynamic_data_unavailable"
    assert missing.required_cl == pytest.approx(required)
    assert check_wing_lift(None, (0, 1)).status == "required_wing_lift_unavailable"


def test_provenance_override_distinguishes_nominal_and_grid(aircraft, settings):
    nominal_source = TailAssumptionSource("CAD-1", "CAD export", "Measured AC spacing")
    range_source = TailAssumptionSource("CAD-2", "Layout study", "Investigate packaging")
    settings = replace(
        settings, tail_arm_m=0.76,
        provenance_overrides={"tail_arm_m": nominal_source, "tail_arm_m_range": range_source},
    )
    study = evaluate_tail_study("reference", aircraft, settings)
    nominal = {r.field_name: r.reference_ids for r in study.nominal.case.provenance}
    varied = study.sensitivities["tail_arm_m"].envelope.cases[0].case
    grid = {r.field_name: r.reference_ids for r in varied.provenance}
    assert "override:tail_arm_m:CAD-1" in nominal["x_tail_ac_m"]
    assert "P06" not in nominal["x_tail_ac_m"]
    assert "I05" in nominal["x_tail_ac_m"]
    assert nominal["wing_cm_ac"] == grid["wing_cm_ac"] == ("B03", "I08")
    assert "override:tail_arm_m_range:CAD-2" in grid["x_tail_ac_m"]
    assert "override:tail_arm_m:CAD-1" not in grid["x_tail_ac_m"]
    assert "Measured AC spacing" in study.source_register["override:tail_arm_m:CAD-1"]
    with pytest.raises(ValueError, match="unknown tail provenance override"):
        replace(settings, provenance_overrides={"typo": nominal_source})
    with pytest.raises(ValueError, match="justification"):
        TailAssumptionSource("CAD-1", "CAD export", "")


def test_cli_overrides_plot_and_export(aircraft, monkeypatch, tmp_path):
    import matplotlib

    matplotlib.use("Agg", force=True)
    baseline = cli.CONFIGURATIONS["baseline"]
    monkeypatch.setattr(cli, "CONFIGURATIONS", {
        "baseline": baseline,
        "shorter-wing": {
            **baseline, "design_variables": {**baseline["design_variables"], "wing_span": 1.8},
        },
    })
    monkeypatch.setattr(cli, "evaluate_aircraft", lambda **_: aircraft)
    monkeypatch.setattr(cli, "report", lambda *_: None)
    monkeypatch.setattr(cli, "plot_comparison", lambda _: {})
    monkeypatch.setattr(cli, "TAIL_STUDY_OVERRIDES", {"shorter-wing": {
        "cg_percent_mac": 27.0,
        "provenance_overrides": {
            "cg_percent_mac": TailAssumptionSource("CG-2", "Mass study", "Loaded estimate"),
        },
    }})
    monkeypatch.setattr(cli, "AERO_SETTINGS", replace(cli.AERO_SETTINGS, cache_dir=tmp_path))
    raw = cli.main(["--tail-study", "--no-plot", "--save-plots", str(tmp_path)])
    assert raw == {"baseline": aircraft, "shorter-wing": aircraft}
    payload = json.loads((tmp_path / "tail_sizing_cases.json").read_text(encoding="utf-8"))
    baseline = payload["configurations"]["baseline"]
    override = payload["configurations"]["shorter-wing"]
    assert payload["schema_version"] == 2 and payload["model_id"]
    solver = payload["aerodynamic_solver_settings"]
    assert solver["cache_dir"] == str(tmp_path)
    assert solver["alphas_deg"] == list(cli.AERO_SETTINGS.alphas_deg)
    assert solver["xfoil"]["ncrit"] == cli.AERO_SETTINGS.xfoil.ncrit
    assert override["wing_design_variables"]["wing_span"] == 1.8
    assert override["wing_design_variables"]["wing_NACA"] == "2410"
    assert "cruise_speed" not in override["wing_design_variables"]
    assert baseline["settings"]["cg_percent_mac"] == cli.TAIL_STUDY_SETTINGS.cg_percent_mac
    assert override["nominal"]["case"]["x_cg_m"] == pytest.approx(0.27 * aircraft.geometry.mac_m)
    assert override["nominal"]["case"]["provenance"]
    assert override["fit"]["samples_alpha_deg_cl"]
    assert override["sensitivities"]["tail_arm_m"]["envelope"]["cases"]
    assert override["nominal_wing_lift"]["status"] == "within_sampled_range"
    assert "Loaded estimate" in override["source_register"]["override:cg_percent_mac:CG-2"]
    assert override["sensitivities"]["tail_arm_m"]["wing_lift_checks"]["nominal"]
    assert (tmp_path / "tail_sensitivities.png").read_bytes().startswith(b"\x89PNG")


def test_wing_only_skips_tail_study(aircraft, monkeypatch, tmp_path):
    monkeypatch.setattr(cli, "evaluate_aircraft", lambda **_: aircraft)
    monkeypatch.setattr(cli, "report", lambda *_: None)
    monkeypatch.setattr(cli, "plot_comparison", lambda _: {})

    def unexpected_tail_study(*_):
        pytest.fail("wing-only evaluation must not call tail sizing")

    monkeypatch.setattr(cli, "evaluate_tail_study", unexpected_tail_study)
    assert cli.main(["--config", "baseline", "--no-plot"]) == {"baseline": aircraft}
    monkeypatch.setattr(cli, "TAIL_STUDY_ENABLED", True)
    cli.main(["--no-tail-study", "--no-plot", "--save-plots", str(tmp_path)])
    assert not list(tmp_path.iterdir())
