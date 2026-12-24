"""Isolated native-core grid convergence experiment for causal source prefixes.

The unmodified strict DEGADIS package is imported from the NH3 evidence
snapshot.  Runtime-only wrappers handle (1) an exact machine-precision source
edge contact and (2) a collection initial step no larger than half of its
actual positive integration interval.  Neither wrapper changes the ODE,
relative error tolerance, source values, or package files.

This is a synthetic numerical probe.  It is not a warm098 calculation, a
validated NH3 phase model, or a production online transport implementation.
"""
from __future__ import annotations

import hashlib
import inspect
import json
from pathlib import Path
import sys
import textwrap
import types

import numpy as np


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V4 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v4_prefix_native_dense_transport" / "prefix_native_dense_transport.py"
NH3_ROOT = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
STRICT = NH3_ROOT / "results" / "ress_revision_20261023" / "strict_source_candidate" / "degadisx_pkg"
OUT = HERE / "result.json"
BASE_DOWNWIND = None
BASE_COLLECT = None


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_candidate(nobs: int, collection_log: list[dict]):
    """Load v4 with the strict package and an explicit observer-grid size."""
    source = V4.read_text(encoding="utf-8")
    source = source.replace(
        'VENDOR = NH3_ROOT / "vendor" / "degadisx_pkg"',
        f"VENDOR = Path(r'{STRICT.as_posix()}')",
    )
    source = source.replace("return np.linspace(bounds[0], bounds[1], 9)",
                            f"return np.linspace(bounds[0], bounds[1], {nobs})")
    source = source.replace("np.linspace(*release_window[\"bounds\"], 9).tolist()",
                            f"np.linspace(*release_window[\"bounds\"], {nobs}).tolist()")
    module = types.ModuleType(f"prefix_grid_{nobs}")
    module.__dict__["__file__"] = str(V4)
    sys.modules[module.__name__] = module
    exec(compile(source, str(V4), "exec"), module.__dict__)

    import degadisx.core.transient as transient
    from degadisx.core.observer import edge

    # Every run gets exactly one wrapper layer.  The strict package module is
    # cached by Python, so restore its untouched methods before constructing
    # the next grid case rather than wrapping a preceding wrapper.
    global BASE_DOWNWIND, BASE_COLLECT
    if BASE_DOWNWIND is None:
        BASE_DOWNWIND = transient.crossing_downwind
        BASE_COLLECT = transient.TransientRun._collect
    else:
        transient.crossing_downwind = BASE_DOWNWIND
        transient.TransientRun._collect = BASE_COLLECT

    # First alter only the Control initial step copied into the native method.
    native_text = textwrap.dedent(inspect.getsource(transient.TransientRun._collect))
    old = 'tup, tdown, er2["stpo"], er2["erro"]'
    if native_text.count(old) != 1:
        raise RuntimeError("unexpected native collector source; no patch applied")
    new = 'tup, tdown, min(er2["stpo"], 0.5 * (tdown - tup)), er2["erro"]'
    namespace = dict(transient.__dict__)
    exec(compile(native_text.replace(old, new), "<interval_scaled_collector>", "exec"), namespace)
    interval_collect = namespace["_collect"]

    def endpoint_downwind(t0, kin, radg, **kwargs):
        start = max(kin.rmax ** (1.0 / kin.alpha1) / kin.aleph + t0, 0.0)
        position, radius = kin.position(start, t0), radg(start)
        residual = position - radius
        tol = 16.0 * abs(float(np.spacing(max(abs(position), abs(radius), 1.0))))
        if abs(residual) <= tol:
            probe = start + max(1.0e-8, 16.0 * abs(float(np.spacing(max(abs(start), 1.0)))))
            if edge(probe, t0, 1.0, kin, radg) >= -tol:
                return start
        return original_downwind(t0, kin, radg, **kwargs)

    original_downwind = transient.crossing_downwind
    transient.crossing_downwind = endpoint_downwind

    def endpoint_collect(self, t0, tup, tdown, xup, xdown):
        t_tol = 16.0 * abs(float(np.spacing(max(abs(tup), abs(tdown), 1.0))))
        x_tol = 16.0 * abs(float(np.spacing(max(abs(xup), abs(xdown), 1.0))))
        if abs(tdown - tup) <= t_tol and abs(xdown - xup) <= x_tol:
            self.last_collection_audit = {
                "status": "ZERO_DURATION_ZERO_LENGTH_CONTACT",
                "ihlf": 0, "last_time_s": float(tdown),
                "expected_end_time_s": float(tdown), "state_finite": True,
                "source_length_positive": False,
            }
            collection_log.append({
                "t0_s": float(t0), "tup_s": float(tup), "tdown_s": float(tdown),
                "rlen_m": 0.0, "layer_present": False,
                "status": "ZERO_DURATION_ZERO_LENGTH_CONTACT",
            })
            return None, np.zeros(5), 0.0
        result = interval_collect(self, t0, tup, tdown, xup, xdown)
        layer, state, rlen = result
        collection_log.append({
            "t0_s": float(t0), "tup_s": float(tup), "tdown_s": float(tdown),
            "rlen_m": float(rlen), "layer_present": layer is not None,
            "state": np.asarray(state, float).tolist(),
            "audit": dict(self.last_collection_audit),
        })
        return result

    transient.TransientRun._collect = endpoint_collect

    original_run = module.run_transient
    def strict_run(*args, **kwargs):
        kwargs.update(strict_source=True, strict_collection=True, strict_profile=True)
        return original_run(*args, **kwargs)
    module.run_transient = strict_run

    def long_source(arm: str):
        # Keep the active table at 31 rows through 600 s; the native adapter
        # permits at most 40 active source rows.
        time_s = np.arange(0.0, 721.0, 20.0)
        rate = np.ones_like(time_s)
        if arm == "b":
            rate[time_s > 600.0] = 3.0
        elif arm != "a":
            raise ValueError("arm must be a or b")
        return time_s, rate
    module.synthetic_source = long_source
    return module, transient


def compact_receptors(result: dict) -> dict:
    return {
        distance: {
            "status": row["status"],
            "concentration_mole_fraction": row["concentration_mole_fraction"],
            "support_m": row.get("support_m"),
        }
        for distance, row in result["receptors"].items()
    }


def compare_grid(low: dict, high: dict) -> dict:
    out = {}
    for key, lo in low.items():
        hi = high[key]
        if lo["status"] != "SUPPORTED" or hi["status"] != "SUPPORTED":
            out[key] = {"status": "UNSUPPORTED_NOT_ZERO_FILLED"}
            continue
        a, b = lo["concentration_mole_fraction"], hi["concentration_mole_fraction"]
        out[key] = {
            "status": "SUPPORTED",
            "absolute_difference": abs(b - a),
            "relative_difference": abs(b - a) / max(abs(b), 1.0e-300),
            "passes_1_percent_development_screen": abs(b - a) / max(abs(b), 1.0e-300) <= 0.01,
        }
    return out


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    report_times = (180.0, 300.0, 600.0)
    grids = (9, 17, 33)
    receptors = np.array([100.0, 200.0, 500.0])
    runs: dict[str, dict] = {}
    strict_package_hashes = {
        str(path.relative_to(STRICT)): sha256(path) for path in STRICT.rglob("*.py")
    }
    for nobs in grids:
        for report_time in report_times:
            for arm in ("a", "b"):
                collection_log: list[dict] = []
                module, transient = load_candidate(nobs, collection_log)
                record = module.run_prefix(module.prefix(arm, report_time), receptors)
                runs[f"n{nobs}_{arm}_{int(report_time)}"] = {
                    "receptors": compact_receptors(record),
                    "observer_failures": record["native_core"]["observer_failures"],
                    "strict_field_valid": record["native_core"]["strict_field_valid"],
                    "collection": collection_log,
                }
    comparisons = {}
    for report_time in report_times:
        for arm in ("a", "b"):
            r9 = runs[f"n9_{arm}_{int(report_time)}"]["receptors"]
            r17 = runs[f"n17_{arm}_{int(report_time)}"]["receptors"]
            r33 = runs[f"n33_{arm}_{int(report_time)}"]["receptors"]
            comparisons[f"{arm}_{int(report_time)}"] = {
                "9_to_17": compare_grid(r9, r17),
                "17_to_33": compare_grid(r17, r33),
            }
    common_17_33 = [
        row for block in comparisons.values() for row in block["17_to_33"].values()
        if row["status"] == "SUPPORTED"
    ]
    data = {
        "status": "COMPLETED_SYNTHETIC_NATIVE_GRID_CONVERGENCE_PROBE",
        "scope": {
            "native_source_observer_pss_ssg_used": True,
            "production_time_local_transport": False,
            "warm098_solution_or_validation": False,
            "physical_accuracy_claim": False,
        },
        "protocol": {
            "prefix_common_through_s": 600.0,
            "future_difference": "arm b is 3 kg/s only after 600 s; otherwise both are 1 kg/s",
            "observer_grids": list(grids), "report_times_s": list(report_times),
            "receptors_m": receptors.tolist(),
            "collector_initial_step": "min(stpo, 0.5*(tdown-tup))",
            "collector_relative_tolerance": 0.003,
            "unsupported_policy": "retain failure/unsupported status; never zero-fill",
        },
        "runs": runs,
        "comparisons": comparisons,
        "common_supported_17_to_33_count": len(common_17_33),
        "all_common_supported_17_to_33_pass_1pct": bool(common_17_33) and all(
            x["passes_1_percent_development_screen"] for x in common_17_33
        ),
        "hashes": {
            "candidate": sha256(Path(__file__)), "v4_input": sha256(V4),
            "strict_package": strict_package_hashes,
        },
        "remaining_limits": [
            "synthetic single-phase source only", "no warm098 field validation",
            "no NH3-water phase/absorption closure", "prefix reruns are not online parcel transport",
            "endpoint and interval-step wrappers are candidate-only",
        ],
    }
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": data["status"], "common_supported_17_to_33_count": data["common_supported_17_to_33_count"],
        "all_common_supported_17_to_33_pass_1pct": data["all_common_supported_17_to_33_pass_1pct"],
        "observer_failures": {k: len(v["observer_failures"]) for k, v in runs.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
