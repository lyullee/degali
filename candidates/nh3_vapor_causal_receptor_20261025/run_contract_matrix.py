"""Execute one independent software-contract matrix case for vapor NH3 local PSS.

This runner does not use observations, detector models, a liquid/aerosol NH3
model, or a full transient concentration field.  Passing it therefore proves
only the listed source-prefix/phase/energy/numerical software contracts.
"""

from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

import numpy as np


HERE = Path(__file__).resolve().parent
REPOSITORY = Path(os.environ.get(
    "DEGALI_REPOSITORY_ROOT",
    r"C:\Users\lyul\Desktop\CodexProjects\DEGALI_LH2_확산모델\repository",
))
STUDY = Path(os.environ.get(
    "RESS_STUDY_ROOT", r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가",
))
CAUSAL = STUDY / "results" / "ress_revision_20261023" / "causal_native_source_candidate"
BASE_PACKET = REPOSITORY / "candidates" / "time_local_observer_20261025" / "v40_local_packet_native_pss"
for entry in (HERE, BASE_PACKET, REPOSITORY / "tools", CAUSAL, CAUSAL / "degadisx_pkg"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from causal_native_source import PrimaryPrefix
from nh3_phase_contract import NH3PhaseHandoff
from nh3_vapor_causal_receptor import (
    LEGACY_DENSITY_REFERENCE,
    LEGACY_ENTHALPY_REFERENCE,
    NH3VaporScope,
    NH3VaporScopeError,
    VaporNH3CausalReceptor,
)
from run_audit import load_case


SPEC_PATH = HERE / "matrix_spec.json"
MODEL_FILES = (
    HERE / "nh3_vapor_causal_receptor.py",
    HERE / "run_audit.py",
    HERE / "run_contract_matrix.py",
    HERE / "matrix_spec.json",
    BASE_PACKET / "interval_characteristic_transport.py",
    BASE_PACKET / "nh3_phase_contract.py",
    CAUSAL / "causal_native_source.py",
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_ready(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): json_ready(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [json_ready(item) for item in value]
    return value


def declared_scope(**changes) -> NH3VaporScope:
    phase = NH3PhaseHandoff(
        vapor_nh3_kg=1.0,
        airborne_liquid_nh3_kg=0.0,
        captured_liquid_nh3_kg=0.0,
        enthalpy_reference=LEGACY_ENTHALPY_REFERENCE,
        density_reference=LEGACY_DENSITY_REFERENCE,
    )
    values = {
        "phase": phase,
        "enthalpy_reference": LEGACY_ENTHALPY_REFERENCE,
        "density_reference": LEGACY_DENSITY_REFERENCE,
    }
    values.update(changes)
    return NH3VaporScope(**values)


def build(case, er1, *, source_step_s: float, pss_distance_step_m: float):
    return VaporNH3CausalReceptor(
        case, er1=er1, scope=declared_scope(), source_step_s=source_step_s,
        pss_distance_step_m=pss_distance_step_m,
    )


def require_audit(audit: dict, criteria: dict) -> None:
    assert audit["future_source_queries"] == criteria["future_source_queries"]
    assert audit["global_ALEPH_used"] == criteria["global_ALEPH_used"]
    assert audit["global_RMAX_used"] == criteria["global_RMAX_used"]
    assert abs(audit["NH3_allocation_residual_kg"]) <= criteria["NH3_allocation_residual_abs_kg_max"]
    assert abs(audit["handoff_energy_allocation_residual_J"]) <= criteria["energy_allocation_residual_abs_J_max"]
    assert audit["max_interval_handoff_energy_residual_J"] <= criteria["interval_handoff_energy_residual_abs_J_max"]


def run_one(*, source_step_s: float, pss_distance_step_m: float, until_s: float, distance_m: float):
    case, er1, inputs = load_case(variable=False)
    model = build(case, er1, source_step_s=source_step_s, pss_distance_step_m=pss_distance_step_m)
    model.advance_to(until_s)
    return model, model.sample_now(distance_m=distance_m), inputs


def concentration(result: dict) -> float | None:
    value = result.get("cc_kg_m3")
    return None if value is None else float(value)


def refinement_case(spec: dict, criteria: dict, *, kind: str) -> dict:
    axes = spec["source_step_s"] if kind == "time" else spec["pss_distance_step_m"]
    rows = []
    for step in axes:
        source_step = float(step) if kind == "time" else float(spec["source_step_s"])
        pss_step = float(spec["pss_distance_step_m"]) if kind == "time" else float(step)
        model, result, _ = run_one(source_step_s=source_step, pss_distance_step_m=pss_step,
                                   until_s=float(spec["until_s"]), distance_m=float(spec["distance_m"]))
        audit = model.audit()
        require_audit(audit, criteria)
        rows.append({
            "source_step_s": source_step,
            "pss_distance_step_m": pss_step,
            "cc_kg_m3": concentration(result),
            "sample_status": result["status"],
            "elapsed_contract": {
                "future_source_queries": audit["future_source_queries"],
                "NH3_allocation_residual_kg": audit["NH3_allocation_residual_kg"],
                "energy_allocation_residual_J": audit["handoff_energy_allocation_residual_J"],
            },
        })
    reference = rows[-1]["cc_kg_m3"]
    for row in rows:
        row["relative_delta_to_finest"] = (
            None if reference in (None, 0.0) or row["cc_kg_m3"] is None
            else (row["cc_kg_m3"] - reference) / reference
        )
    return {"kind": f"{kind}_refinement", "rows": rows,
            "interpretation": "numerical sensitivity only; no concentration-accuracy claim"}


def field_slice_case(spec: dict, criteria: dict) -> dict:
    case, er1, _ = load_case(variable=False)
    model = build(case, er1, source_step_s=float(spec["source_step_s"]),
                  pss_distance_step_m=float(spec["pss_distance_step_m"]))
    model.advance_to(float(spec["until_s"]))
    audit = model.audit()
    require_audit(audit, criteria)
    rows = []
    for distance in spec["distance_m"]:
        value = model.sample_now(distance_m=float(distance))
        rows.append({
            "distance_m": float(distance), "status": value["status"],
            "cc_kg_m3": concentration(value), "physical_zero": value["physical_zero"],
            "history_cutoff_s": value["source_history_cutoff_s"],
        })
    return {"kind": "local_space_slice", "rows": rows,
            "interpretation": "local packet output/withhold states, not a validated receptor field"}


def thermo_phase_case(spec: dict, criteria: dict) -> dict:
    model, _, _ = run_one(source_step_s=float(spec["source_step_s"]),
                          pss_distance_step_m=float(spec["pss_distance_step_m"]),
                          until_s=float(spec["until_s"]), distance_m=10.0)
    audit = model.audit()
    require_audit(audit, criteria)
    table = model.source.blanket.th
    inversions = []
    for handoff in model.source.handoffs:
        if "reference_enthalpy_J_kg" not in handoff:
            continue
        state = table.properties(handoff["wc"], handoff["wa"], handoff["reference_enthalpy_J_kg"], ifl=2)
        inversions.append({
            "enthalpy_residual_J_kg": float(state.enthalpy - handoff["reference_enthalpy_J_kg"]),
            "temperature_residual_K": float(state.temp - handoff["temperature_K"]),
            "density_residual_kg_m3": float(state.rho - handoff["density_kg_m3"]),
        })
    max_enthalpy = max(abs(row["enthalpy_residual_J_kg"]) for row in inversions)
    assert max_enthalpy <= criteria["thermo_enthalpy_inversion_abs_J_kg_max"]

    rejections = {}
    invalid = {
        "wrong_enthalpy_reference": lambda: declared_scope(enthalpy_reference="external_absolute"),
        "wrong_density_reference": lambda: declared_scope(density_reference="external_absolute"),
        "airborne_liquid_nh3": lambda: declared_scope(phase=NH3PhaseHandoff(1.0, 0.01, 0.0, LEGACY_ENTHALPY_REFERENCE, LEGACY_DENSITY_REFERENCE)),
        "captured_liquid_nh3": lambda: declared_scope(phase=NH3PhaseHandoff(1.0, 0.0, 0.01, LEGACY_ENTHALPY_REFERENCE, LEGACY_DENSITY_REFERENCE)),
    }
    base_case, er1, _ = load_case(variable=False)
    for name, factory in invalid.items():
        try:
            VaporNH3CausalReceptor(base_case, er1=er1, scope=factory())
        except NH3VaporScopeError as exc:
            rejections[name] = str(exc)
        else:
            raise AssertionError(f"{name} was accepted")
    liquid_case, er1, _ = load_case(variable=False)
    liquid_case.source.fracv[1] = 0.01
    try:
        run = build(liquid_case, er1, source_step_s=float(spec["source_step_s"]),
                    pss_distance_step_m=float(spec["pss_distance_step_m"]))
        run.advance_to(1.0)
    except NH3VaporScopeError as exc:
        rejections["source_fracv_nonzero"] = str(exc)
    else:
        raise AssertionError("source_fracv_nonzero was accepted")
    return {"kind": "thermo_inversion_and_phase_fail_closed", "handoff_count": len(inversions),
            "max_enthalpy_inversion_residual_J_kg": max_enthalpy,
            "max_temperature_reconstruction_difference_K": max(abs(x["temperature_residual_K"]) for x in inversions),
            "max_density_reconstruction_difference_kg_m3": max(abs(x["density_residual_kg_m3"]) for x in inversions),
            "expected_rejections": rejections,
            "interpretation": "legacy gas-mixture thermo consistency and unsupported-phase rejection only"}


def paired_prefix_cases():
    case, er1, _ = load_case(variable=False)
    left, right = deepcopy(case), deepcopy(case)
    times = np.array([0.0, 0.5, 5.0, 10.0, 15.0, 20.0])
    for item in (left, right):
        raw = item.source
        for name in PrimaryPrefix.fields:
            setattr(raw, name, np.interp(times, raw.time, getattr(raw, name)))
        raw.time = times.copy()
    right.source.rate[4:] *= 3.0
    right.source.radius[4:] *= 5.0
    right.source.temp[4:] = 203.0
    return left, right, er1


def prefix_case(spec: dict, criteria: dict) -> dict:
    left, right, er1 = paired_prefix_cases()
    lhs = build(left, er1, source_step_s=float(spec["source_step_s"]),
                pss_distance_step_m=float(spec["pss_distance_step_m"]))
    rhs = build(right, er1, source_step_s=float(spec["source_step_s"]),
                pss_distance_step_m=float(spec["pss_distance_step_m"]))
    rows = []
    for clock in spec["clock_s"]:
        lhs.advance_to(float(clock)); rhs.advance_to(float(clock))
        for distance in spec["distance_m"]:
            a = lhs.sample_now(distance_m=float(distance))
            b = rhs.sample_now(distance_m=float(distance))
            assert a["status"] == b["status"]
            ca, cb = concentration(a), concentration(b)
            delta = None if ca is None or cb is None else abs(ca - cb)
            if delta is not None:
                assert delta <= criteria["identical_prefix_cc_abs_kg_m3_max"]
            rows.append({"clock_s": float(clock), "distance_m": float(distance),
                         "status": a["status"], "left_cc_kg_m3": ca,
                         "right_cc_kg_m3": cb, "absolute_difference_kg_m3": delta})
    for model in (lhs, rhs):
        require_audit(model.audit(), criteria)
    return {"kind": "identical_past_different_future_isolation", "future_mutation_start_s": 15.0,
            "rows": rows, "interpretation": "online prefix-causality check, not physical forecast validation"}


def run_case(name: str, spec: dict, criteria: dict) -> dict:
    if name == "time_refinement":
        return refinement_case(spec, criteria, kind="time")
    if name == "space_refinement":
        return refinement_case(spec, criteria, kind="space")
    if name == "field_slice":
        return field_slice_case(spec, criteria)
    if name == "thermo_phase":
        return thermo_phase_case(spec, criteria)
    if name == "prefix_isolation":
        return prefix_case(spec, criteria)
    raise ValueError(f"unknown matrix case {name}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("all", "time_refinement", "space_refinement", "field_slice", "thermo_phase", "prefix_isolation"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
    names = list(spec["cases"]) if args.case == "all" else [args.case]
    started = time.perf_counter()
    results = {name: run_case(name, spec["cases"][name], spec["pass_criteria"]) for name in names}
    payload = {
        "status": "SOFTWARE_CONTRACT_MATRIX_PASSED_NOT_RECEPTOR_FIELD_VALIDATED",
        "schema": spec["schema"],
        "requested_case": args.case,
        "results": results,
        "criteria": spec["pass_criteria"],
        "fixture_sha256": sha256(SPEC_PATH),
        "candidate_sha256": {str(path): sha256(path) for path in MODEL_FILES},
        "external_input_sha256": run_one(source_step_s=0.1, pss_distance_step_m=0.25, until_s=0.1, distance_m=0.0)[2],
        "elapsed_s": time.perf_counter() - started,
        "qualification": {
            "source_prefix_software_contract": True,
            "receptor_concentration_field_validation": False,
            "sensor_or_detector_validation": False,
            "liquid_or_aerosol_nh3_validation": False,
            "independent_experimental_validation": False,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(json_ready(payload), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(payload["status"], args.output, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
