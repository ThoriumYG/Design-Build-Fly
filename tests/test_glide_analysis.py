"""Glide force balance, provider compatibility and standalone reporting."""

import json
from dataclasses import replace
from math import cos, hypot, isnan, sin, sqrt

import pytest

from aerodynamics.glide_analysis import (
    GlideInputs,
    GlideSample,
    GlideSweep,
    evaluate_aircraft_glide,
    evaluate_glide,
    solve_glide_point,
)


@pytest.fixture
def inputs():
    return GlideInputs(10, 2, 1, 10, "synthetic.v1", "Synthetic", {"source": "Analytical test"})


def _speed(inputs, cl, cd):
    weight = inputs.mass_kg * inputs.g_mps2
    return sqrt(2 * weight / (inputs.rho_kg_m3 * inputs.reference_area_m2 * hypot(cl, cd)))


def test_exact_force_balance_and_interpolation_from_nonpositive_lift(inputs):
    speed = _speed(inputs, 0.8, 0.6)
    sweep = GlideSweep(speed, (GlideSample(-0.2, 0.6, -2), GlideSample(1.0, 0.6, 4)),
                       level_flight_power_w=610)
    point = solve_glide_point(sweep, inputs)
    op, perf = point.operating_point, point.performance
    assert point.equilibrium_valid
    assert op.sample_indices == (0, 1)
    assert op.alpha_deg == pytest.approx(3)
    assert op.method == "linear_coefficients_bisection"
    assert op.cl == pytest.approx(0.8)
    assert perf.lift_n == pytest.approx(80)
    assert perf.drag_n == pytest.approx(60)
    assert hypot(perf.lift_n, perf.drag_n) == pytest.approx(100)
    assert perf.lift_n == pytest.approx(100 * cos(perf.glide_angle_rad))
    assert perf.drag_n == pytest.approx(100 * sin(perf.glide_angle_rad))
    assert perf.glide_ratio == pytest.approx(4 / 3)
    assert perf.sink_rate_mps == pytest.approx(speed * perf.drag_n / 100)
    assert perf.horizontal_speed_mps == pytest.approx(8)
    assert abs(perf.resultant_force_residual_n) < 1e-8
    assert point.shallow_sink_rate_mps == pytest.approx(6.1)


@pytest.mark.parametrize("gap", [None, GlideSample(0.8, 0.6, valid=False),
                                 GlideSample(float("nan"), 0.6), GlideSample(0.8, 0)])
def test_does_not_interpolate_over_invalid_samples(inputs, gap):
    sweep = GlideSweep(10, (GlideSample(0.5, 0.6), gap, GlideSample(1.0, 0.6)))
    point = solve_glide_point(sweep, inputs)
    assert point.status == "no_equilibrium"
    assert point.performance is None


def test_missing_nonphysical_and_outside_sampled_data(inputs):
    empty = solve_glide_point(GlideSweep(10, (), "provider unavailable"), inputs)
    assert empty.status == "aerodynamic_data_unavailable"
    assert empty.detail == "provider unavailable"
    nonphysical = solve_glide_point(GlideSweep(10, (GlideSample(-0.8, 0.6),)), inputs)
    assert not nonphysical.equilibrium_valid
    outside = solve_glide_point(GlideSweep(10, (GlideSample(0.7, 0.6),)), inputs)
    assert outside.status == "no_equilibrium"


def test_multiple_roots_within_one_segment_and_across_gaps(inputs):
    a, b = GlideSample(0.1, 1.05), GlideSample(1.05, 0.1)
    result = solve_glide_point(GlideSweep(10, (a, b)), inputs)
    assert result.status == "ambiguous_equilibrium" and result.root_count == 2
    repeated = GlideSample(0.8, 0.6)
    result = solve_glide_point(GlideSweep(10, (repeated, None, repeated)), inputs)
    assert result.status == "ambiguous_equilibrium" and result.root_count == 2
    result = solve_glide_point(GlideSweep(10, (repeated, repeated)), inputs)
    assert result.status == "ambiguous_equilibrium" and result.root_count is None


def test_shared_endpoint_and_tangency_each_count_as_one_root(inputs):
    samples = (GlideSample(0.7, 0.6), GlideSample(0.8, 0.6), GlideSample(0.9, 0.6))
    point = solve_glide_point(GlideSweep(10, samples), inputs)
    assert point.equilibrium_valid and point.root_count == 1
    assert point.operating_point.sample_indices == (1, 1)
    center = sqrt(0.5)
    tangent = GlideSweep(10, (GlideSample(center - 0.2, center + 0.2),
                             GlideSample(center + 0.2, center - 0.2)))
    point = solve_glide_point(tangent, inputs)
    assert point.equilibrium_valid and point.root_count == 1
    assert point.operating_point.method == "linear_coefficients_tangent"


def test_parabolic_reference_best_glide_and_sampled_sink(inputs):
    cd0, k = 0.02, 0.08
    analytical_cl = sqrt(cd0 / k)
    samples = tuple(GlideSample(cl, cd0 + k * cl**2) for cl in
                    (0.25, 0.4, analytical_cl, 0.65, 0.8, 0.9, 1, 1.2))
    sweeps = [GlideSweep(_speed(inputs, s.cl, s.cd), samples) for s in samples]
    study = evaluate_glide(sweeps, inputs)
    assert study.best_glide.value == pytest.approx(1 / (2 * sqrt(cd0 * k)))
    assert study.best_glide.coverage == study.minimum_sink.coverage == "bracketed"
    min_sample = min(samples, key=lambda s: _speed(inputs, s.cl, s.cd) * s.cd / hypot(s.cl, s.cd))
    assert study.minimum_sink.true_airspeed_mps == pytest.approx(
        _speed(inputs, min_sample.cl, min_sample.cd),
    )
    with_gap = [replace(s, samples=()) if s.true_airspeed_mps == sweeps[1].true_airspeed_mps
                else s for s in sweeps]
    assert evaluate_glide(with_gap, inputs).best_glide.coverage == "adjacent_unavailable"
    assert evaluate_glide(sweeps[:3], inputs).best_glide.coverage == "evaluated_grid_boundary"


def test_increased_drag_at_fixed_lift_coefficient(inputs):
    def point(cd):
        return solve_glide_point(
            GlideSweep(_speed(inputs, 0.8, cd), (GlideSample(0.8, cd),)), inputs,
        ).performance
    low, high = point(0.04), point(0.08)
    assert high.glide_ratio < low.glide_ratio
    assert high.glide_angle_rad > low.glide_angle_rad
    assert high.sink_rate_mps > low.sink_rate_mps


def test_future_provider_can_supply_trimmed_states_without_angle_or_llt(inputs):
    custom = replace(inputs, aerodynamic_model_id="coupled_trim.v1")
    data = GlideSweep(10, (GlideSample(0.8, 0.6, trim_status="provider_verified"),))
    study = evaluate_glide([data], custom)
    point = study.points[0]
    assert point.equilibrium_valid
    assert point.operating_point.alpha_deg is None
    assert point.operating_point.trim_status == "provider_verified"
    interpolated = solve_glide_point(replace(data, samples=(
        GlideSample(0.7, 0.6, trim_status="provider_verified"),
        GlideSample(0.9, 0.6, trim_status="provider_verified"),
    )), custom)
    assert interpolated.operating_point.trim_status == "interpolated_trim_unverified"


@pytest.fixture
def aircraft():
    import pandas as pd

    from aerodynamics.aircraft_analysis import (
        AircraftEvaluation,
        FlightEvaluation,
        StallEstimate,
        WingGeometry,
    )

    sweep = pd.DataFrame({
        "alpha_deg": [0.0, 3.0, 6.0, 9.0, 12.0],
        "CL": [0.2, 0.6, 0.8, 1.1, 2.0],
        "CD": [0.1] * 5, "CD_aircraft": [0.2] * 5,
        "valid": [True, True, False, True, True], "converged": True,
    })
    polar = sweep.iloc[[0, 1, 3]]
    flight = FlightEvaluation(10, 1.0, sweep, polar, None, None, "test", ())
    return AircraftEvaluation(
        WingGeometry(2, 2, 2, 1), 10, 0.2, 0.1,
        {v: replace(flight, velocity_mps=v) for v in (10, 14, 18)},
        StallEstimate(None, "unavailable", ()),
    )


def test_adapter_uses_supported_branch_and_existing_drag(aircraft):
    studies = evaluate_aircraft_glide("fixture", aircraft, rho_kg_m3=1, g_mps2=10)
    wing, total = studies["wing_only"], studies["estimated_aircraft"]
    assert wing.points[0].status == total.points[0].status == "no_equilibrium"
    assert wing.points[1].operating_point.cd == pytest.approx(0.1)
    assert total.points[1].operating_point.cd == pytest.approx(0.2)
    assert total.points[1].performance.sink_rate_mps > wing.points[1].performance.sink_rate_mps


def test_cli_comparison_figures_and_json(aircraft, monkeypatch, tmp_path):
    import matplotlib

    import main_aerodynamics as cli

    matplotlib.use("Agg", force=True)
    # Explicitly invalidate the interior velocity to check the plotted break.
    flight = aircraft.flights[14]
    analyzed = replace(aircraft, flights={
        14: flight, 16: replace(flight, velocity_mps=16, sweep=None), 18: aircraft.flights[18],
    })
    calls = []

    def evaluate_once(**kwargs):
        calls.append(kwargs["velocities_mps"])
        return analyzed

    monkeypatch.setattr(cli, "evaluate_aircraft", evaluate_once)
    monkeypatch.setattr(cli, "report", lambda *_: None)
    monkeypatch.setattr(cli, "plot_comparison", lambda _: {})
    baseline_config = cli.CONFIGURATIONS["baseline"]
    monkeypatch.setattr(cli, "CONFIGURATIONS", {
        "baseline": baseline_config, "comparison": baseline_config,
    })
    returned = cli.main(["--glide-study", "--config", "baseline", "comparison",
                         "--no-plot", "--save-plots", str(tmp_path)])
    assert tuple(returned) == ("baseline", "comparison")
    assert calls == [baseline_config["velocities_mps"]] * 2
    payload = json.loads((tmp_path / "glide_results.json").read_text())
    assert payload["model_id"] == "dbf.steady_glide.translational.v1"
    baseline = payload["configurations"]["baseline"]
    wing = baseline["references"]["wing_only"]
    assert wing["inputs"]["provenance"]["configuration"] == "baseline"
    assert wing["points"][1]["status"] == "aerodynamic_data_unavailable"
    assert baseline["wing_design_variables"]["wing_span"] == 2
    for name in ("glide_ratio", "sink_polar"):
        assert (tmp_path / f"{name}.png").read_bytes().startswith(b"\x89PNG")

    import matplotlib.pyplot as plt
    studies = evaluate_aircraft_glide("baseline", analyzed, rho_kg_m3=1, g_mps2=10)
    figures = cli.plot_glide_comparison({"baseline": studies})
    for fig in figures.values():
        line = fig.axes[0].lines[0]
        assert len(line.get_ydata()) == 3 and isnan(line.get_ydata()[1])
        plt.close(fig)


def test_optional_glide_preserves_wing_only_and_tail_modes(aircraft, monkeypatch):
    import main_aerodynamics as cli

    monkeypatch.setattr(cli, "evaluate_aircraft", lambda **_: aircraft)
    monkeypatch.setattr(cli, "report", lambda *_: None)
    called = []
    monkeypatch.setattr(cli, "report_tail_studies", lambda study: called.append(study))

    def unexpected(*args, **kwargs):
        pytest.fail("glide study was not enabled")

    monkeypatch.setattr(cli, "evaluate_aircraft_glide", unexpected)
    assert cli.main(["--config", "baseline", "--no-plot"]) == {"baseline": aircraft}
    cli.main(["--config", "baseline", "--tail-study", "--no-glide-study", "--no-plot"])
    assert tuple(called[0]) == ("baseline",)
