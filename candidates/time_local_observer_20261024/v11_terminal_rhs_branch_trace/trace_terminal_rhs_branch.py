"""Read-only trace of the observer's source-edge derivative branch at 180 s."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V8 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v8_terminal_fraction_65_129" / "run_terminal_fraction.py"
OUT = HERE / "result.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_candidate():
    code = V8.read_text(encoding="utf-8").replace(
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), required=True)',
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), default=0.5)',
    )
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader("v8_rhs_branch", loader=None))
    module.__dict__["__file__"] = str(V8)
    exec(compile(code, str(V8), "exec"), module.__dict__)
    return module.load_fraction_candidate()


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    candidate = load_candidate()
    module, transient = candidate.load_candidate(9, [])
    calls: list[dict] = []
    original = transient.Observer.derivatives

    def traced(self, time, y, dery, t0, rlen):
        state = original(self, time, y, dery, t0, rlen)
        # This range includes only source-end collector calls, not the
        # distance-domain downwind model.
        if time > 179.9999:
            xi = self.kin.position(time, t0)
            rg = self.v.radg_at(time)
            calls.append({
                "time_s": float(time), "t0_s": float(t0), "rlen_m": float(rlen),
                "xi_m": float(xi), "radius_m": float(rg),
                "edge_residual_m": float(abs(xi) - rg), "outside_branch": bool(state.outside),
                "state_before_rhs": [float(value) for value in y],
                "rhs": [float(value) for value in dery],
            })
        return state

    transient.Observer.derivatives = traced
    result = module.run_prefix(module.prefix("a", 180.0), np.array([100.0, 200.0, 500.0]))
    terminal = [call for call in calls if call["rlen_m"] > 0.0]
    inside = [call for call in terminal if not call["outside_branch"]]
    outside = [call for call in terminal if call["outside_branch"]]
    OUT.write_text(json.dumps({
        "status": "COMPLETED_READ_ONLY_RHS_BRANCH_TRACE",
        "scope": {"source_or_native_package_modified": False, "ode_changed": False,
                  "tolerance_changed": False, "minimum_step_changed": False,
                  "positive_collector_deleted": False},
        "native_result": result,
        "summary": {"terminal_calls": len(terminal), "inside_calls": len(inside),
                    "outside_calls": len(outside),
                    "inside_rhs_nonzero": sum(any(abs(v) > 0.0 for v in c["rhs"]) for c in inside),
                    "outside_rhs_zero": sum(all(v == 0.0 for v in c["rhs"]) for c in outside)},
        "terminal_calls": terminal,
        "interpretation_boundary": "The trace tests only whether the native RHS changes branch at the source edge. It is not a solver replacement or validity claim.",
        "hashes": {"candidate": sha256(Path(__file__)), "v8": sha256(V8)},
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"summary": {"terminal_calls": len(terminal), "inside_calls": len(inside), "outside_calls": len(outside)}, "first": terminal[:2], "last": terminal[-2:]}, indent=2))


if __name__ == "__main__":
    main()
