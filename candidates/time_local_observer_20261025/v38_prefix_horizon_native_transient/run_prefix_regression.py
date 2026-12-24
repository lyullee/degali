"""Executable identical-past/divergent-future regression for v38.

Outputs JSON evidence; it never writes inside ``repository/src``.
"""
from __future__ import annotations

from copy import deepcopy
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "tools"))
from prefix_native_transport import (
    PrefixHorizonNativeTransient, fixed_sensor_concentration,
    native_case_from, sha256,
)
from run_causal_native_source_experiment import load_case


def jsonable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    return value


def divergent_future(case, horizon_s: float):
    """Knot-less test: source samples through the cut are untouched.

    The real fixture has no 5-s knot; changing its next table row would alter
    a full-table linear interpolation.  v38 must nevertheless not look at
    that row under its stated left-hold online contract.
    """
    out = deepcopy(case)
    src = out.source
    later = out.source.time > horizon_s
    out.source.rate[later] *= 3.0
    out.source.radius[later] *= 1.7
    out.source.temp[later] += 8.0
    return out


def summary(output):
    handoff = output.source.handoff()
    return {
        "aleph": float(handoff["aleph"]), "rmax_m": float(handoff["rmax"]),
        "tend_s": float(handoff["tend"]), "observer_count": len(output.field.observers),
        "observer_failures": len(output.field.failures), "rows": int(len(output.field.rows)),
    }


def run_one(case, er1, horizon_s):
    start = time.perf_counter()
    candidate = PrefixHorizonNativeTransient(case, horizon_s=horizon_s, er1=er1, nobs=3)
    try:
        output = candidate.run()
        return {"status": "COMPLETED", "elapsed_s": time.perf_counter()-start,
                "summary": summary(output), "audit": candidate.audit(output)}
    except Exception as exc:  # failures are evidence, not hidden retries
        return {"status": "FAILED", "elapsed_s": time.perf_counter()-start,
                "error_type": type(exc).__name__, "message": str(exc),
                "contract": candidate.contract.__dict__}


def sensor_refresh(case, er1, *, horizon_s, times_s, distance_m):
    start = time.perf_counter()
    # Thirty observers are required for a meaningful early fixed-sensor
    # snapshot; three are adequate for the inexpensive prefix leakage check.
    candidate = PrefixHorizonNativeTransient(case, horizon_s=horizon_s, er1=er1, nobs=30)
    try:
        output = candidate.run()
        sensors = [fixed_sensor_concentration(output, distance_m=distance_m, time_s=t) for t in times_s]
        return {"status": "COMPLETED", "elapsed_s": time.perf_counter()-start,
                "audit": candidate.audit(output), "sensors": sensors}
    except Exception as exc:
        return {"status": "FAILED", "elapsed_s": time.perf_counter()-start,
                "error_type": type(exc).__name__, "message": str(exc)}


def compare_sensor_series(a, b):
    pairs = []
    for left, right in zip(a.get("sensors", []), b.get("sensors", [])):
        pair = {"time_s": left.get("time_s"), "left_status": left["status"],
                "right_status": right["status"]}
        if left["status"] == right["status"] == "COMPLETED_NATIVE_DEG3_ACCESSOR":
            denom = max(abs(left["cc_kg_m3"]), 1e-30)
            pair["relative_change_percent"] = 100.0 * abs(right["cc_kg_m3"]-left["cc_kg_m3"])/denom
            pair["cc_left_kg_m3"] = left["cc_kg_m3"]
            pair["cc_right_kg_m3"] = right["cc_kg_m3"]
        pairs.append(pair)
    return pairs


def run_original_source(case, er1):
    """Original native DEG1/CRFG path, intentionally supplied full history."""
    sys.path.insert(0, str(REPO / "src"))
    from degali.run import run_source
    start = time.perf_counter()
    try:
        result = run_source(native_case_from(case), er1=er1)
        h = result.handoff()
        return {"status": "COMPLETED", "elapsed_s": time.perf_counter()-start,
                "aleph": float(h["aleph"]), "rmax_m": float(h["rmax"]),
                "tend_s": float(h["tend"])}
    except Exception as exc:
        return {"status": "FAILED", "elapsed_s": time.perf_counter()-start,
                "error_type": type(exc).__name__, "message": str(exc)}


def main():
    # Five seconds keeps this smoke regression bounded while exercising the
    # complete native source/observer/PSS/SSG pathway twice.
    horizon_s = 5.0
    case, er1, input_hashes = load_case(variable=False)
    future_changed = divergent_future(case, horizon_s)
    original_a = run_original_source(case, er1)
    original_b = run_original_source(future_changed, er1)
    a = run_one(case, er1, horizon_s)
    b = run_one(future_changed, er1, horizon_s)
    equality = None
    if a["status"] == b["status"] == "COMPLETED":
        equality = a["summary"] == b["summary"] and a["audit"]["native_source_handoff"] == b["audit"]["native_source_handoff"]
    # Increasing the available prefix intentionally re-runs the legacy
    # single-ALEPH/RMAX formulation.  This measures, rather than conceals,
    # whether already elapsed fixed-sensor estimates move.
    h1, h2, sensor_m = 30.0, 60.0, 30.0
    sample_times = [16.0, 25.0, 30.0]
    refresh_h1 = sensor_refresh(case, er1, horizon_s=h1, times_s=sample_times, distance_m=sensor_m)
    refresh_h2 = sensor_refresh(case, er1, horizon_s=h2, times_s=sample_times, distance_m=sensor_m)
    report = {
        "candidate": "v38_prefix_horizon_native_transient",
        "status": "PASS" if equality is True else "FAIL_OR_WITHHELD",
        "test": "knot-less source table: samples through 5 s unchanged; later table rows diverge; left-hold cutoff must not inspect right bracket",
        "same_prefix_result_identical": equality,
        "original_source_unchanged": True,
        "input_hashes": input_hashes,
        "candidate_hashes": {p.name: sha256(p) for p in (HERE / "prefix_native_transport.py", HERE / "run_prefix_regression.py")},
        "original_full_history_source_path": {"run_a": original_a, "run_b": original_b},
        "refresh_horizon_consistency": {
            "h1_s": h1, "h2_s": h2, "sensor_distance_m": sensor_m,
            "sample_times_s": sample_times, "h1": refresh_h1, "h2": refresh_h2,
            "comparison": compare_sensor_series(refresh_h1, refresh_h2),
        },
        "run_a": a, "run_b": b,
    }
    (HERE / "prefix_regression_audit.json").write_text(json.dumps(jsonable(report), indent=2), encoding="utf-8")
    print(json.dumps(jsonable(report), indent=2))
    if equality is not True:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
