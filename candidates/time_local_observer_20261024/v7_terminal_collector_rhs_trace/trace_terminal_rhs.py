"""Read-only RHS-time audit of the unresolved 180 s terminal collector."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V5 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v5_native_prefix_grid_convergence" / "run_grid_convergence.py"
OUT = HERE / "result.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_v5():
    spec = importlib.util.spec_from_file_location("v5_rhs_trace", V5)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load v5 candidate")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    v5 = load_v5()
    collection_log: list[dict] = []
    module, transient = v5.load_candidate(9, collection_log)
    import degadisx.core.observer as observer

    active: dict | None = None
    calls: list[dict] = []
    original_collect = transient.TransientRun._collect
    original_derivatives = observer.Observer.derivatives

    def traced_collect(self, t0, tup, tdown, xup, xdown):
        nonlocal active
        active = {
            "t0_s": float(t0), "tup_s": float(tup), "tdown_s": float(tdown),
            "xup_m": float(xup), "xdown_m": float(xdown),
        }
        try:
            return original_collect(self, t0, tup, tdown, xup, xdown)
        finally:
            active = None

    def traced_derivatives(self, time_s, *args, **kwargs):
        if active is not None:
            low, high = active["tup_s"], active["tdown_s"]
            amount = max(low - time_s, time_s - high, 0.0)
            tolerance = 16.0 * abs(float(np.spacing(max(abs(low), abs(high), 1.0))))
            calls.append({
                **active, "requested_time_s": float(time_s),
                "outside_interval_s": float(amount),
                "within_16_ulp": bool(amount <= tolerance),
                "tolerance_s": tolerance,
            })
        return original_derivatives(self, time_s, *args, **kwargs)

    transient.TransientRun._collect = traced_collect
    observer.Observer.derivatives = traced_derivatives
    result = module.run_prefix(module.prefix("a", 180.0), np.array([100.0, 200.0, 500.0]))
    terminal = [row for row in calls if row["tdown_s"] > 179.0]
    outside = [row for row in terminal if row["outside_interval_s"] > 0.0]
    data = {
        "status": "COMPLETED_READ_ONLY_RHS_TIME_TRACE",
        "scope": {
            "source_or_ode_modified": False,
            "rhs_time_normalization_tested": False,
            "uses_existing_v5_runtime_endpoint_and_interval_step_candidate": True,
        },
        "native_result": result,
        "terminal_collector_rhs_calls": terminal,
        "terminal_out_of_interval_calls": outside,
        "terminal_call_count": len(terminal),
        "terminal_out_of_interval_count": len(outside),
        "all_terminal_outside_calls_within_16_ulp": bool(outside) and all(
            row["within_16_ulp"] for row in outside
        ),
        "hashes": {"trace_candidate": sha256(Path(__file__)), "v5_script": sha256(V5)},
    }
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({
        "terminal_call_count": len(terminal),
        "terminal_out_of_interval_count": len(outside),
        "all_terminal_outside_calls_within_16_ulp": data["all_terminal_outside_calls_within_16_ulp"],
        "observer_failures": result["native_core"]["observer_failures"],
    }, indent=2))


if __name__ == "__main__":
    main()
