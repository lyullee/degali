"""Read-only component trace for the 180 s terminal native observer collector.

This does not change the source, native package, collector step, tolerances or
ODE.  It only records RKGST's two step-doubling estimates at rejected steps.
"""
from __future__ import annotations

import hashlib
import importlib.util
import inspect
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V8 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v8_terminal_fraction_65_129" / "run_terminal_fraction.py"
OUT = HERE / "result_v2.json"
NAMES = ("hwidth_m", "mrate_kg_s", "crate_kg_s", "bdarate_kg_s", "hrate_W")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_fraction_candidate():
    code = V8.read_text(encoding="utf-8")
    code = code.replace(
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), required=True)',
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), default=0.5)',
    )
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader("v8_component_trace", loader=None))
    module.__dict__["__file__"] = str(V8)
    exec(compile(code, str(V8), "exec"), module.__dict__)
    return module.load_fraction_candidate()


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    candidate = load_fraction_candidate()
    module, transient = candidate.load_candidate(9, [])
    import degadisx.core.rkgst as rk

    events = []
    original = rk.rkgst
    source = inspect.getsource(original).replace("def rkgst(", "def traced_rkgst(", 1)
    marker = """            if delt > prmt[3]:  # label 250 -- error too great\n"""
    inject = """            if delt > prmt[3]:  # label 250 -- error too great
                if prmt[0] > 179.9:
                    trace_components=[]
                    for trace_i in range(ndim):
                        trace_y1=float(aux[3,trace_i])
                        trace_y2=float(y[trace_i])
                        trace_sum=trace_y1+trace_y2
                        trace_denominator=abs(trace_sum)
                        if trace_denominator == 0.0:
                            trace_denominator=0.25*abs(trace_y1)
                        if trace_denominator == 0.0:
                            trace_denominator=ERRSET
                        # ``dery`` has been overwritten by the ODE RHS at this
                        # point.  ``aux[7]`` preserves the caller's RKGST
                        # relative-error weight (2/15 times that weight).
                        trace_weight=float(aux[7,trace_i] * 15.0 / 2.0)
                        trace_error=float(aux[7,trace_i]*abs(trace_y1-trace_y2)/trace_denominator)
                        trace_components.append(dict(index=int(trace_i),y_double_step=trace_y1,
                            y_two_half_steps=trace_y2,absolute_difference=abs(trace_y1-trace_y2),
                            denominator=trace_denominator,relative_error_weight=trace_weight,
                            weighted_relative_error=trace_error))
                    TRACE_EVENTS.append(dict(lower=float(prmt[0]),upper=float(prmt[1]),x=float(x),h=float(h),
                        stpmin=float(stpmin),tolerance=float(prmt[3]),delta=float(delt),
                        components=trace_components,will_fail=bool(abs(h)<stpmin)))
"""
    if source.count(marker) != 1:
        raise RuntimeError("unexpected RKGST rejection marker")
    source = source.replace(marker, inject, 1)
    namespace = dict(original.__globals__, TRACE_EVENTS=events)
    exec(compile(source, "<traced_rkgst_components>", "exec"), namespace)
    traced = namespace["traced_rkgst"]
    transient.rkgst = traced
    transient.TransientRun._collect.__globals__["rkgst"] = traced
    for cell in transient.TransientRun._collect.__closure__ or ():
        captured = cell.cell_contents
        if callable(captured) and getattr(captured, "__name__", None) == "_collect":
            captured.__globals__["rkgst"] = traced

    result = module.run_prefix(module.prefix("a", 180.0), np.array([100.0, 200.0, 500.0]))
    for event in events:
        for component in event["components"]:
            component["physical_quantity"] = NAMES[component["index"]]
    terminal = [event for event in events if event["lower"] > 179.9]
    OUT.write_text(json.dumps({
        "status": "COMPLETED_READ_ONLY_COMPONENT_TRACE",
        "scope": {"source_or_native_package_modified": False, "ode_changed": False,
                  "tolerance_changed": False, "minimum_step_changed": False,
                  "positive_collector_deleted": False},
        "state_order": list(NAMES),
        "native_result": result,
        "terminal_rejections": terminal,
        "interpretation_boundary": "This records the native relative-only RKGST estimator; it does not establish a repair or a physically valid 180 s field.",
        "hashes": {"candidate": sha256(Path(__file__)), "v8": sha256(V8)},
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(terminal, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
