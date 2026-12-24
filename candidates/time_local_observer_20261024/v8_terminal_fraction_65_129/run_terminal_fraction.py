"""Run the unresolved 180 s prefix terminal collector at two interval starts.

The native package is never edited.  Each fraction runs in a fresh process so
the runtime wrapper stack cannot leak between 0.5 and 0.25 trials.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np


parser = argparse.ArgumentParser()
parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), required=True)
args = parser.parse_args()
HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V5 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v5_native_prefix_grid_convergence" / "run_grid_convergence.py"
OUT = HERE / f"result_fraction_{str(args.fraction).replace('.', 'p')}.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_fraction_candidate():
    code = V5.read_text(encoding="utf-8")
    needle = 'min(er2["stpo"], 0.5 * (tdown - tup))'
    if code.count(needle) != 1:
        raise RuntimeError("expected one v5 interval-step expression")
    code = code.replace(needle, f'min(er2["stpo"], {args.fraction} * (tdown - tup))')
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader("v5_fraction", loader=None))
    module.__dict__["__file__"] = str(V5)
    exec(compile(code, str(V5), "exec"), module.__dict__)
    return module


def receptor_summary(record: dict) -> dict:
    return {
        key: {
            "status": value["status"],
            "concentration_mole_fraction": value["concentration_mole_fraction"],
            "support_m": value.get("support_m"),
        }
        for key, value in record["receptors"].items()
    }


def compact_collection(rows: list[dict]) -> dict:
    positive = [row for row in rows if row.get("rlen_m", 0.0) > 0.0]
    terminal = max(positive, key=lambda row: row["tdown_s"]) if positive else None
    return {
        "total_records": len(rows),
        "positive_rlen_records": len(positive),
        "layer_present_records": sum(bool(row.get("layer_present")) for row in rows),
        "zero_duration_contacts": sum(row.get("status") == "ZERO_DURATION_ZERO_LENGTH_CONTACT" for row in rows),
        "terminal_positive_collector": terminal,
        "note": "state is a native collector state vector; no independent physical mass/energy closure is claimed",
    }


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    candidate = load_fraction_candidate()
    runs = {}
    for nobs in (65, 129):
        for arm in ("a", "b"):
            collection: list[dict] = []
            module, transient = candidate.load_candidate(nobs, collection)
            record = module.run_prefix(module.prefix(arm, 180.0), np.array([100.0, 200.0, 500.0]))
            runs[f"n{nobs}_{arm}"] = {
                "observer_failures": record["native_core"]["observer_failures"],
                "strict_field_valid": record["native_core"]["strict_field_valid"],
                "receptors": receptor_summary(record),
                "collection": compact_collection(collection),
            }
    data = {
        "status": "COMPLETED_180S_TERMINAL_INTERVAL_FRACTION_PROBE",
        "scope": {
            "source_or_native_package_modified": False,
            "ode_and_relative_error_tolerance_changed": False,
            "positive_collector_deleted_or_zero_filled": False,
            "endpoint_contact_and_interval_step_are_runtime_candidate_only": True,
        },
        "protocol": {
            "time_s": 180.0, "observer_grids": [65, 129], "arms": ["a", "b"],
            "fraction": args.fraction,
            "collector_initial_step": f"min(stpo, {args.fraction}*(tdown-tup))",
            "receptors_m": [100.0, 200.0, 500.0],
        },
        "runs": runs,
        "hashes": {"candidate": sha256(Path(__file__)), "v5_source": sha256(V5)},
    }
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({
        "fraction": args.fraction,
        "failures": {key: len(value["observer_failures"]) for key, value in runs.items()},
        "terminal_positive_rlen": {key: value["collection"]["terminal_positive_collector"]["rlen_m"] if value["collection"]["terminal_positive_collector"] else None for key, value in runs.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
