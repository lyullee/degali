from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    return import_module("replay_ffi_dynamic_aligned")


def test_guard_shutoff_does_not_change_measured_mass_before_scored_stop(replay):
    run = SimpleNamespace(flow_time_s=np.array([0., 1., 2., 3.]),
                          sensor_time_s=np.array([0., 1., 2., 3.]),
                          mass_flow_g_s=np.array([0., 2., 4., 6.]),
                          source_path=Path("source.csv"))
    schedule, audit = replay.measured_schedule(run, 1.5)
    assert schedule.mass_between(0, 1.5) == pytest.approx(0.00225)
    assert audit["source_mass_in_scored_interval_kg"] == pytest.approx(0.00225)
    assert schedule.time_s[-2:] == pytest.approx((1.5, 1.52))
    assert schedule.rate_kg_s[-2:] == pytest.approx((.003, 0.))
    with pytest.raises(ValueError, match="overlap"):
        replay.measured_schedule(run, 4)


def test_native_clock_alignment_never_extrapolates_or_moves_peaks(replay):
    run = SimpleNamespace(sensor_time_s=np.array([0., .5, 1., 1.5, 2., 3.]),
                          sensor_percent={"s": np.array([0., 1., 2., 3., 4., 6.])})
    t, observed, predicted = replay.aligned_observations(
        run, "s", np.array([.5, 1., 1.5]), np.array([1., 2., 3.]), 2.)
    np.testing.assert_array_equal(t, [.5, 1., 1.5])
    np.testing.assert_array_equal(predicted, observed)


def test_missing_threshold_crossing_is_reported_as_missed_detection(replay):
    metrics = replay.score(np.array([0., 1., 2.]), np.array([0., 4., 6.]), np.zeros(3))
    assert metrics["thresholds"]["4.0"]["observed_arrival_s"] == 1
    assert metrics["thresholds"]["4.0"]["predicted_arrival_s"] is None
    assert metrics["thresholds"]["4.0"]["arrival_error_s"] is None
    assert metrics["thresholds"]["4.0"]["false_negative_samples"] == 2
    assert metrics["MAPE_observed_at_least_0p5_vol_pct"] == 100


def test_checkpoint_restart_retains_cold_start_trajectory(replay):
    from dataclasses import replace
    from degali.addons.fast_obstacle_transport_3d import FastObstacleReceptor3D
    config = replace(replay.build_config(duration_s=.04, cell_size_m=.1),
                     scalar_time_step_s=.02, store_scalar_fields=False)
    sensors = (FastObstacleReceptor3D("source-near", (.5, .45, .35)),)
    whole = replay.solve_resolved_obstacle_flow_3d(config, receptors=sensors)
    first = replay.solve_resolved_obstacle_flow_3d(config, receptors=sensors, stop_time_s=.02)
    second = replay.solve_resolved_obstacle_flow_3d(config, receptors=sensors,
                                                  restart_state=first.restart_state)
    # Iterative projection warm starts differ after reload. Require <1e-6
    # vol%-point absolute error, far below the sensor resolution, not bit parity.
    np.testing.assert_allclose(second.concentration_vol_percent,
                               whole.concentration_vol_percent, rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(second.receptor_traces_vol_percent["source-near"][-1],
                               whole.receptor_traces_vol_percent["source-near"][-1],
                               rtol=1e-5, atol=1e-6)
