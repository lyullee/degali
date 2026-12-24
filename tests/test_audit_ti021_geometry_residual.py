from __future__ import annotations

import pytest

from tools.audit_ti021_geometry_residual import _metric


def test_metric_uses_positive_observation_relative_dose_error() -> None:
    result = _metric([
        {
            "observed_dose_vol_percent_s": 10.0,
            "predicted_dose_vol_percent_s": 8.0,
        },
        {
            "observed_dose_vol_percent_s": 20.0,
            "predicted_dose_vol_percent_s": 30.0,
        },
    ])

    assert result["positive_sensor_count"] == 2
    assert result["dose_mape_percent"] == pytest.approx(35.0)
    assert result["signed_relative_bias_percent"] == pytest.approx(15.0)
    assert result["median_prediction_to_observation_ratio"] == pytest.approx(1.15)
