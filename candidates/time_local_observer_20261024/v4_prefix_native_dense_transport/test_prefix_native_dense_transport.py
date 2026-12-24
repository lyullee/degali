from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from prefix_native_dense_transport import compare_prefixes, prefix, synthetic_source


def test_synthetic_histories_match_through_cutoff():
    ta, qa = synthetic_source("a")
    tb, qb = synthetic_source("b")
    assert np.array_equal(ta, tb)
    assert np.array_equal(qa[ta <= 120.0], qb[tb <= 120.0])
    assert np.any(qa[ta > 120.0] != qb[tb > 120.0])


def test_prefix_never_contains_future_knots():
    spec = prefix("b", 90.0)
    assert spec.source_time_s[-1] == 90.0
    assert np.all(spec.source_time_s <= spec.report_time_s)


def test_unsupported_values_are_not_zero_filled():
    left = {"receptors": {"500.0": {"status": "UNSUPPORTED_NATIVE_FIELD_EXTENT"}}}
    right = {"receptors": {"500.0": {"status": "UNSUPPORTED_NATIVE_FIELD_EXTENT"}}}
    result = compare_prefixes(left, right)["500.0"]
    assert result["status"] == "UNSUPPORTED_NOT_ZERO_FILLED"
    assert "absolute_difference_mole_fraction" not in result


def test_native_failure_is_not_treated_as_supported_field_value():
    left = {"receptors": {"100.0": {"status": "WITHHELD_NATIVE_OBSERVER_FAILURE"}}}
    right = {"receptors": {"100.0": {"status": "WITHHELD_NATIVE_OBSERVER_FAILURE"}}}
    result = compare_prefixes(left, right)["100.0"]
    assert result["status"] == "UNSUPPORTED_NOT_ZERO_FILLED"
