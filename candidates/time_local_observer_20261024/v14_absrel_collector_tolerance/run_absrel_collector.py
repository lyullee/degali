"""Candidate-only absolute-plus-relative error control for native collectors.

The native source, ODE/RHS, positive collectors and relative tolerance remain
unchanged.  Only the RKGST collector acceptance denominator receives a stated
physical absolute floor, to prevent a vanishing terminal state from being
judged solely by relative difference.  Downwind PSS/SSG retain native RKGST.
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
OUT = HERE / "result.json"

# hwidth [m], mrate/crate/bdarate [kg/s], hrate [W].  At the terminal
# 33.22-us collector, the rate floors bound a collected-mass contribution by
# 3.322e-19 kg at 1x (and 3.322e-21 kg at 0.01x), before the 2/15 RKGST
# step-doubling factor.  These are numerical-error budgets, not sources.
BASE_ATOL = np.array([1.0e-8, 1.0e-14, 1.0e-14, 1.0e-14, 1.0e-9])
STATE_UNITS = ("m", "kg/s", "kg/s", "kg/s", "W")
PRISTINE_COLLECT = None
PRISTINE_DOWNWIND = None


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_fraction_candidate():
    code = V8.read_text(encoding="utf-8").replace(
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), required=True)',
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), default=0.5)',
    )
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader("v8_absrel", loader=None))
    module.__dict__["__file__"] = str(V8)
    exec(compile(code, str(V8), "exec"), module.__dict__)
    return module.load_fraction_candidate()


def absrel_rkgst(atol_multiplier: float):
    """Compile a collector-local RKGST with an absolute-plus-relative test."""
    import degadisx.core.rkgst as rk
    original = rk.rkgst
    source = inspect.getsource(original).replace("def rkgst(", "def absrel_rkgst(", 1)
    old = '''                arg = abs(aux[3, i] + y[i])
                if arg == 0.0:
                    arg = 0.25 * abs(aux[3, i])
                if arg == 0.0:
                    arg = ERRSET
                rer = aux[7, i] * abs(aux[3, i] - y[i]) / arg
'''
    new = '''                # Native relative term is preserved.  The added floor is
                # equivalent to accepting when (2/15)*weight*|dy| <=
                # rtol*|y_double+y_half| + atol_i.
                native_relative = abs(aux[3, i] + y[i])
                atol_i = ABS_TOL[i] * ATOL_MULTIPLIER
                arg = native_relative + atol_i / max(abs(prmt[3]), 1.0e-300)
                rer = aux[7, i] * abs(aux[3, i] - y[i]) / arg
'''
    if source.count(old) != 1:
        raise RuntimeError("unexpected RKGST error-estimator source")
    namespace = dict(original.__globals__, ABS_TOL=BASE_ATOL, ATOL_MULTIPLIER=float(atol_multiplier))
    exec(compile(source.replace(old, new, 1), "<absrel_collector_rkgst>", "exec"), namespace)
    return namespace["absrel_rkgst"]


def receptor_summary(record: dict) -> dict:
    return {key: {"status": row["status"], "concentration_mole_fraction": row["concentration_mole_fraction"],
                  "support_m": row.get("support_m")} for key, row in record["receptors"].items()}


def run_case(nobs: int, report_time: float, arm: str, atol_multiplier: float) -> dict:
    global PRISTINE_COLLECT, PRISTINE_DOWNWIND
    if PRISTINE_COLLECT is not None:
        import degadisx.core.transient as strict_transient
        strict_transient.TransientRun._collect = PRISTINE_COLLECT
        strict_transient.crossing_downwind = PRISTINE_DOWNWIND
    candidate = load_fraction_candidate()
    collection: list[dict] = []
    module, transient = candidate.load_candidate(nobs, collection)
    if PRISTINE_COLLECT is None:
        PRISTINE_COLLECT, PRISTINE_DOWNWIND = candidate.BASE_COLLECT, candidate.BASE_DOWNWIND
    patched = absrel_rkgst(atol_multiplier)
    transient.rkgst = patched
    # ``interval_collect`` dynamically compiled by v5 holds its own globals.
    wrapped = transient.TransientRun._collect
    for cell in wrapped.__closure__ or ():
        captured = cell.cell_contents
        if callable(captured) and captured.__name__ == "_collect":
            captured.__globals__["rkgst"] = patched
    record = module.run_prefix(module.prefix(arm, report_time), np.array([100.0, 200.0, 500.0]))
    terminal = [row for row in collection if row.get("rlen_m", 0.0) > 0.0]
    terminal = max(terminal, key=lambda row: row["tdown_s"]) if terminal else None
    return {"receptors": receptor_summary(record), "observer_failures": record["native_core"]["observer_failures"],
            "strict_field_valid": record["native_core"]["strict_field_valid"], "collection": collection,
            "terminal_positive_collector": terminal}


def compare_scales(left: dict, right: dict) -> dict:
    out = {}
    for key, row in left["receptors"].items():
        other = right["receptors"][key]
        if row["status"] != "SUPPORTED" or other["status"] != "SUPPORTED":
            out[key] = {"status": "UNSUPPORTED_NOT_ZERO_FILLED"}
            continue
        a, b = float(row["concentration_mole_fraction"]), float(other["concentration_mole_fraction"])
        out[key] = {"status": "SUPPORTED", "absolute_difference": abs(a-b),
                    "relative_difference": abs(a-b)/max(abs(b), 1e-300)}
    return out


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    scales = (1.0, 0.1, 0.01)
    runs = {}
    for scale in scales:
        for nobs in (65, 129):
            for time_s in (180.0, 300.0, 600.0):
                for arm in ("a", "b"):
                    runs[f"atol{scale:g}_n{nobs}_{arm}_{int(time_s)}"] = run_case(nobs, time_s, arm, scale)
    comparisons = {}
    for nobs in (65, 129):
        for time_s in (180, 300, 600):
            for arm in ("a", "b"):
                k1=f"atol1_n{nobs}_{arm}_{time_s}"; k01=f"atol0.1_n{nobs}_{arm}_{time_s}"; k001=f"atol0.01_n{nobs}_{arm}_{time_s}"
                comparisons[f"n{nobs}_{arm}_{time_s}"] = {"1_to_0p1": compare_scales(runs[k1], runs[k01]),
                                                           "0p1_to_0p01": compare_scales(runs[k01], runs[k001])}
    data = {"status": "COMPLETED_ABSREL_COLLECTOR_TOLERANCE_CANDIDATE",
            "scope": {"strict_package_modified": False, "source_modified": False, "ode_rhs_modified": False,
                      "native_relative_tolerance_preserved": True, "positive_collectors_preserved": True,
                      "changed_only": "collector RKGST error denominator gets physical absolute floors"},
            "protocol": {"observer_grids": [65, 129], "report_times_s": [180, 300, 600], "arms": ["a", "b"],
                         "receptors_m": [100, 200, 500], "atol_multipliers": list(scales),
                         "base_atol": [{"state": name, "value": float(value), "unit": unit} for name,value,unit in zip(("hwidth","mrate","crate","bdarate","hrate"), BASE_ATOL, STATE_UNITS)],
                         "acceptance": "(2/15)*weight*abs(y_double-y_half) <= rtol*abs(y_double+y_half) + atol_i",
                         "mass_bound_terminal_kg": {"1x": 3.322e-19, "0.1x": 3.322e-20, "0.01x": 3.322e-21}},
            "runs": runs, "comparisons": comparisons,
            "interpretation_boundary": "Candidate-only numerical experiment. It does not validate the physical source or authorize a production solver change.",
            "hashes": {"candidate": sha256(Path(__file__)), "v8": sha256(V8)}}
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"status": data["status"], "failures": {key: len(value["observer_failures"]) for key,value in runs.items()}}, indent=2))


if __name__ == "__main__":
    main()
