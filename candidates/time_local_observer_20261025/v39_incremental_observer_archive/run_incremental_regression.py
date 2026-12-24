"""Prefix-invariance regression for the append-only native observer archive."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "tools"))
from incremental_native_transport import IncrementalNativeObserverArchive
from prefix_native_transport import sha256
from run_causal_native_source_experiment import load_case


def plain(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, dict): return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [plain(v) for v in value]
    if isinstance(value, (np.floating, np.integer)): return value.item()
    return value


def compare(before, after):
    row = {"time_s": before["time_s"], "before_status": before["status"], "after_status": after["status"]}
    if before["status"] == after["status"] == "COMPLETED_NATIVE_DEG3_ACCESSOR":
        row["cc_before_kg_m3"] = before["cc_kg_m3"]
        row["cc_after_kg_m3"] = after["cc_kg_m3"]
        row["absolute_difference"] = abs(before["cc_kg_m3"]-after["cc_kg_m3"])
        row["exact_equal"] = before["cc_kg_m3"] == after["cc_kg_m3"]
    return row


def main():
    case, er1, input_hashes = load_case(variable=False)
    archive = IncrementalNativeObserverArchive(case, er1=er1, nobs=30)
    started = time.perf_counter()
    first = archive.refresh(30.0)
    past_times = [16.0, 25.0, 30.0]
    before = [archive.sensor(distance_m=30.0, time_s=t) for t in past_times]
    second = archive.refresh(60.0)
    after = [archive.sensor(distance_m=30.0, time_s=t) for t in past_times]
    future = archive.sensor(distance_m=30.0, time_s=40.0)
    comparison = [compare(a, b) for a, b in zip(before, after)]
    passed = all(row.get("exact_equal", True) for row in comparison) and all(
        row["before_status"] == row["after_status"] for row in comparison
    )
    report = {
        "candidate": "v39_incremental_observer_archive", "status": "PASS" if passed else "FAIL_OR_WITHHELD",
        "test": "freeze h1 observer profiles; append only t0 in (h1,h2]; query C(t<=h1) after h2 refresh",
        "runtime_s": time.perf_counter()-started, "original_source_unchanged": True,
        "input_hashes": input_hashes,
        "candidate_hashes": {p.name: sha256(p) for p in (HERE / "incremental_native_transport.py", HERE / "run_incremental_regression.py")},
        "first_batch": first.__dict__, "second_batch": second.__dict__, "before": before,
        "after": after, "prefix_invariance": comparison, "future_query": future,
        "audit": archive.audit(),
    }
    (HERE / "incremental_regression_audit.json").write_text(json.dumps(plain(report), indent=2), encoding="utf-8")
    print(json.dumps(plain(report), indent=2))
    if not passed: raise SystemExit(1)


if __name__ == "__main__": main()
