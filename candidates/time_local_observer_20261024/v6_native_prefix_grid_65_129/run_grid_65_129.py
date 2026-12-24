"""Higher-observer continuation of v5; v5 results are read-only evidence."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V5_DIR = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v5_native_prefix_grid_convergence"
V5_SCRIPT = V5_DIR / "run_grid_convergence.py"
V5_RESULT = V5_DIR / "result.json"
OUT = HERE / "result.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_v5_module():
    spec = importlib.util.spec_from_file_location("v5_grid_candidate", V5_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load v5 candidate")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compact(record: dict) -> dict:
    return {
        receptor: {
            "status": value["status"],
            "concentration_mole_fraction": value["concentration_mole_fraction"],
            "support_m": value.get("support_m"),
        }
        for receptor, value in record["receptors"].items()
    }


def compare(lower: dict, upper: dict) -> dict:
    answer = {}
    for receptor, low in lower.items():
        high = upper[receptor]
        if low["status"] != "SUPPORTED" or high["status"] != "SUPPORTED":
            answer[receptor] = {"status": "UNSUPPORTED_NOT_ZERO_FILLED"}
            continue
        delta = abs(high["concentration_mole_fraction"] - low["concentration_mole_fraction"])
        relative = delta / max(abs(high["concentration_mole_fraction"]), 1.0e-300)
        answer[receptor] = {
            "status": "SUPPORTED", "absolute_difference": delta,
            "relative_difference": relative,
            "passes_1_percent_development_screen": relative <= 0.01,
        }
    return answer


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    v5 = load_v5_module()
    prior = json.loads(V5_RESULT.read_text(encoding="utf-8"))
    grids = (65, 129)
    report_times = (300.0, 600.0)
    receptors = np.array([100.0, 200.0, 500.0])
    runs = {}
    for nobs in grids:
        for report_time in report_times:
            for arm in ("a", "b"):
                collection = []
                module, transient = v5.load_candidate(nobs, collection)
                record = module.run_prefix(module.prefix(arm, report_time), receptors)
                runs[f"n{nobs}_{arm}_{int(report_time)}"] = {
                    "receptors": compact(record),
                    "observer_failures": record["native_core"]["observer_failures"],
                    "strict_field_valid": record["native_core"]["strict_field_valid"],
                    "collection": collection,
                }
    comparisons = {}
    trend = {}
    for report_time in report_times:
        for arm in ("a", "b"):
            key = f"{arm}_{int(report_time)}"
            c65 = runs[f"n65_{arm}_{int(report_time)}"]["receptors"]
            c129 = runs[f"n129_{arm}_{int(report_time)}"]["receptors"]
            c33 = prior["runs"][f"n33_{arm}_{int(report_time)}"]["receptors"]
            c17 = prior["runs"][f"n17_{arm}_{int(report_time)}"]["receptors"]
            comparisons[key] = {"65_to_129": compare(c65, c129)}
            trend[key] = {}
            for receptor, row in comparisons[key]["65_to_129"].items():
                old = prior["comparisons"][key]["17_to_33"][receptor]
                if row["status"] != "SUPPORTED" or old["status"] != "SUPPORTED":
                    trend[key][receptor] = {"status": "INSUFFICIENT_COMMON_SUPPORT"}
                    continue
                previous = old["relative_difference"]
                current = row["relative_difference"]
                trend[key][receptor] = {
                    "status": "SUPPORTED",
                    "17_to_33_relative_difference": previous,
                    "65_to_129_relative_difference": current,
                    "change_ratio": current / previous if previous > 0.0 else None,
                    "257_needed_by_current_1pct_screen": current > 0.01,
                    "note": "A further grid is an experiment, not a justified convergence extrapolation.",
                }
    common = [
        value for block in comparisons.values() for value in block["65_to_129"].values()
        if value["status"] == "SUPPORTED"
    ]
    data = {
        "status": "COMPLETED_SYNTHETIC_NATIVE_GRID_65_129",
        "scope": {
            "v5_preserved_read_only": True,
            "native_source_observer_pss_ssg_used": True,
            "warm098_solution_or_validation": False,
            "production_online_transport": False,
        },
        "protocol": {
            "grids": list(grids), "report_times_s": list(report_times),
            "receptors_m": receptors.tolist(),
            "same_endpoint_and_interval_step_candidate_as_v5": True,
            "1pct_screen": "applied only to common native-supported, failure-free receptor values",
        },
        "runs": runs,
        "comparisons": comparisons,
        "trend_from_v5": trend,
        "common_supported_65_to_129_count": len(common),
        "all_common_supported_65_to_129_pass_1pct": bool(common) and all(
            row["passes_1_percent_development_screen"] for row in common
        ),
        "hashes": {"candidate": sha256(Path(__file__)), "v5_script": sha256(V5_SCRIPT), "v5_result": sha256(V5_RESULT)},
        "limitations": [
            "180 s terminal collector failure remains outside this extension and is not erased",
            "synthetic single-phase source only", "no phase-water closure", "no warm098 validation",
            "higher observer count is not by itself a physical accuracy proof",
        ],
    }
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": data["status"],
        "common_supported_65_to_129_count": data["common_supported_65_to_129_count"],
        "all_common_supported_65_to_129_pass_1pct": data["all_common_supported_65_to_129_pass_1pct"],
        "observer_failure_counts": {key: len(value["observer_failures"]) for key, value in runs.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
