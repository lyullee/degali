"""Candidate-only event-aware treatment of zero-measure observer contacts.

The strict package is imported unchanged.  A raw terminal collector result is
always retained in the audit.  Only a contact demonstrated to have no *open*
source-interior time support is withheld from plume seeding; finite interior
intervals continue through the same native RKGST/PSS/SSG route.
"""
from __future__ import annotations

from decimal import Decimal, getcontext
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V8 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v8_terminal_fraction_65_129" / "run_terminal_fraction.py"
OUT = HERE / "result_v2.json"
getcontext().prec = 80
PRISTINE_COLLECT = None
PRISTINE_DOWNWIND = None


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_fraction_candidate():
    code = V8.read_text(encoding="utf-8").replace(
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), required=True)',
        'parser.add_argument("--fraction", type=float, choices=(0.5, 0.25), default=0.5)',
    )
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader("v8_event_aware", loader=None))
    module.__dict__["__file__"] = str(V8)
    exec(compile(code, str(V8), "exec"), module.__dict__)
    return module.load_fraction_candidate()


def finite_inside_support(kin, radg_at, t0: float, tup: float, tdown: float) -> dict:
    """Classify open interior support without treating a boundary point as area."""
    # The endpoints are deliberately excluded: a single source-edge equality
    # has zero time measure and cannot supply a finite slab integral.
    grid = np.linspace(tup, tdown, 513, dtype=float)[1:-1]
    residual = np.array([abs(kin.position(float(t), t0)) - radg_at(float(t)) for t in grid])
    inside = residual < 0.0
    endpoint = [abs(kin.position(t, t0)) - radg_at(t) for t in (tup, tdown)]
    kind = "FINITE_OPEN_INTERIOR" if bool(np.any(inside)) else "ZERO_MEASURE_EDGE_TOUCH_OR_OUTSIDE"
    return {"kind": kind, "interior_sample_count": int(np.count_nonzero(inside)),
            "sample_count": int(len(grid)), "minimum_interior_residual_m": float(np.min(residual)),
            "endpoint_residual_m": [float(value) for value in endpoint]}


def decimal_position(kin, t: float, t0: float) -> str:
    """80-digit re-evaluation of the stored floating-point kinematic inputs."""
    td, t0d = Decimal(str(t)), Decimal(str(t0))
    dt = td - t0d
    if dt <= 0:
        return str(-Decimal(str(kin.rmax)))
    base = Decimal(str(kin.aleph)) * dt
    alpha1 = Decimal(str(kin.alpha1))
    return str((alpha1 * base.ln()).exp() - Decimal(str(kin.rmax)))


def regression_suite() -> dict:
    """Regression probes for finite crossing, touch, and small physical shifts."""
    class Kin:
        def position(self, t, _t0): return t - 1.0
    kin = Kin()
    def classify(radius, left, right):
        return finite_inside_support(kin, lambda _t: radius, 0.0, left, right)["kind"]
    return {
        "finite_inside_crossing": classify(0.5, 0.0, 2.0),
        "exact_edge_touch": classify(0.5, 0.0, 0.5),
        "left_physical_perturbation": classify(0.49, 0.0, 0.5),
        "right_physical_perturbation": classify(0.51, 0.0, 0.5),
        "expected": {"finite_inside_crossing": "FINITE_OPEN_INTERIOR",
                     "exact_edge_touch": "ZERO_MEASURE_EDGE_TOUCH_OR_OUTSIDE",
                     "left_physical_perturbation": "ZERO_MEASURE_EDGE_TOUCH_OR_OUTSIDE",
                     "right_physical_perturbation": "FINITE_OPEN_INTERIOR"},
    }


def receptors_summary(record: dict) -> dict:
    return {key: {"status": row["status"], "concentration_mole_fraction": row["concentration_mole_fraction"],
                  "support_m": row.get("support_m")} for key, row in record["receptors"].items()}


def run_case(nobs: int, report_time: float, arm: str) -> dict:
    global PRISTINE_COLLECT, PRISTINE_DOWNWIND
    # The strict package module is cached between cases. Restore only the
    # functions this candidate previously overlaid before constructing a fresh
    # wrapper stack; no package file is changed.
    if PRISTINE_COLLECT is not None:
        import degadisx.core.transient as strict_transient
        strict_transient.TransientRun._collect = PRISTINE_COLLECT
        strict_transient.crossing_downwind = PRISTINE_DOWNWIND
    candidate = load_fraction_candidate()
    collection: list[dict] = []
    module, transient = candidate.load_candidate(nobs, collection)
    if PRISTINE_COLLECT is None:
        PRISTINE_COLLECT = candidate.BASE_COLLECT
        PRISTINE_DOWNWIND = candidate.BASE_DOWNWIND
    wrapped_collect = transient.TransientRun._collect
    closures = [cell.cell_contents for cell in (wrapped_collect.__closure__ or ())]
    interval_collect = next((item for item in closures if callable(item) and item.__name__ == "_collect"), None)
    if interval_collect is None:
        raise RuntimeError("could not obtain candidate interval collector")

    def event_aware_collect(self, t0, tup, tdown, xup, xdown):
        # Retain v5's existing exact zero-duration/zero-length contact path.
        # It is distinct from the positive-length terminal edge case below.
        t_tol = 16.0 * abs(float(np.spacing(max(abs(tup), abs(tdown), 1.0))))
        x_tol = 16.0 * abs(float(np.spacing(max(abs(xup), abs(xdown), 1.0))))
        if abs(tdown - tup) <= t_tol and abs(xdown - xup) <= x_tol:
            return wrapped_collect(self, t0, tup, tdown, xup, xdown)
        support = finite_inside_support(self.kin, self.v.radg_at, t0, tup, tdown)
        if support["kind"] == "FINITE_OPEN_INTERIOR":
            result = interval_collect(self, t0, tup, tdown, xup, xdown)
            layer, state, rlen = result
            collection.append({"status": "FINITE_OPEN_INTERIOR_NATIVE_RESULT", "t0_s": float(t0),
                               "tup_s": float(tup), "tdown_s": float(tdown), "rlen_m": float(rlen),
                               "support": support, "returned_state": np.asarray(state, float).tolist(),
                               "layer_present": layer is not None, "audit": dict(self.last_collection_audit)})
            return result

        # Retain the actual raw native integration result and audit.  It is
        # never used as a plume seed because it has no finite open support.
        old_strict = self.strict_collection
        self.strict_collection = False
        try:
            layer, state, rlen = interval_collect(self, t0, tup, tdown, xup, xdown)
            raw_audit = dict(self.last_collection_audit)
        finally:
            self.strict_collection = old_strict
        decimal_end = decimal_position(self.kin, tdown, t0)
        collection.append({"status": "ZERO_MEASURE_CONTACT_RAW_RESULT_RETAINED_NOT_SEEDED",
                           "t0_s": float(t0), "tup_s": float(tup), "tdown_s": float(tdown),
                           "rlen_m": float(rlen), "support": support,
                           "stored_float_xdown_m": float(xdown), "decimal_xdown_m": decimal_end,
                           "returned_state": np.asarray(state, float).tolist(),
                           "layer_present": layer is not None, "raw_audit": raw_audit})
        self.last_collection_audit = {"status": "ZERO_MEASURE_CONTACT_NOT_PLUME_SEEDED",
                                      "raw_audit": raw_audit, "support": support,
                                      "state_finite": bool(np.all(np.isfinite(state)),
                                      )}
        # Return the actual native state, rather than zeros, with no layer so
        # the native supervisor records this as a no-plume event.
        return None, state, rlen

    transient.TransientRun._collect = event_aware_collect
    record = module.run_prefix(module.prefix(arm, report_time), np.array([100.0, 200.0, 500.0]))
    return {"receptors": receptors_summary(record), "observer_failures": record["native_core"]["observer_failures"],
            "strict_field_valid": record["native_core"]["strict_field_valid"], "collection": collection}


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    regressions = regression_suite()
    if any(regressions[key] != value for key, value in regressions["expected"].items()):
        raise RuntimeError(f"event support regression failed: {regressions}")
    runs = {}
    for nobs in (65, 129):
        for time_s in (180.0, 300.0, 600.0):
            for arm in ("a", "b"):
                runs[f"n{nobs}_{arm}_{int(time_s)}"] = run_case(nobs, time_s, arm)
    data = {"status": "COMPLETED_EVENT_AWARE_ZERO_MEASURE_CONTACT_CANDIDATE",
            "scope": {"strict_package_modified": False, "source_modified": False, "ode_modified": False,
                      "relative_tolerance_modified": False, "positive_interval_deleted": False,
                      "zero_measure_raw_state_retained": True},
            "protocol": {"observer_grids": [65, 129], "report_times_s": [180, 300, 600], "arms": ["a", "b"],
                         "receptors_m": [100, 200, 500], "collector_initial_step": "min(stpo,0.5*(tdown-tup))",
                         "classification": "open interior support sampled at 511 interior time points; endpoint alone is zero measure"},
            "regressions": regressions, "runs": runs,
            "interpretation_boundary": "This candidate resolves only a demonstrated endpoint branch discontinuity. It is neither warm098 validation nor a general solver replacement.",
            "hashes": {"candidate": sha256(Path(__file__)), "v8": sha256(V8)}}
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"status": data["status"], "failures": {key: len(value["observer_failures"]) for key, value in runs.items()},
                      "valid": {key: value["strict_field_valid"] for key, value in runs.items()}}, indent=2))


if __name__ == "__main__":
    main()
