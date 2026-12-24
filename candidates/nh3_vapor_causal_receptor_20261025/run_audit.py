"""Run one declared vapor-NH3 prefix and write a scoped audit artifact.

This intentionally has no external-data download, scheduler submission, or
claim of receptor validation.  The source inputs are hash-recorded so an
independent public benchmark can later use the identical input boundary.
"""

from __future__ import annotations

import argparse
import hashlib
import json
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
for entry in (REPOSITORY / "tools", CAUSAL / "degadisx_pkg", CAUSAL, BASE_PACKET, HERE):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from degadisx.core.atmosphere import StabilityDefaults
from degadisx.core.thermo import AmbientConditions, GasProperties
from degadisx.io.inp import Case, SourceTable
from nh3_phase_contract import NH3PhaseHandoff
from nh3_vapor_causal_receptor import (
    LEGACY_DENSITY_REFERENCE,
    LEGACY_ENTHALPY_REFERENCE,
    NH3VaporScope,
    VaporNH3CausalReceptor,
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_case(*, variable: bool) -> tuple[Case, Path, dict]:
    if variable:
        design = STUDY / "results/ress_revision_20261023/full_domain_holdout/physical/cold/independent_lhs_000/design.json"
        data = json.loads(design.read_text(encoding="utf-8"))
        row = next(item for item in data["variants"] if item["variant"] == "physical_reference")
    else:
        design = STUDY / "results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/design.json"
        data = json.loads(design.read_text(encoding="utf-8"))
        row = data["variants"][0]
    template = STUDY / data["case_template"]
    arrays = STUDY / row["source_arrays"]
    raw = json.loads(template.read_text(encoding="utf-8"))
    raw.update(
        gas=GasProperties(**raw["gas"]),
        ambient=AmbientConditions(**raw["ambient"]),
        stability=StabilityDefaults(**raw["stability"]),
    )
    with np.load(arrays) as values:
        raw["source"] = SourceTable(**{key: values[key].copy() for key in values.files})
    er1 = next((STUDY / "results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/transport").glob("*.er1"))
    evidence = {str(item): sha256(item) for item in (design, template, arrays, er1)}
    return Case(**raw), er1, evidence


def json_ready(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {str(key): json_ready(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [json_ready(item) for item in value]
    return value


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--until-s", type=float, default=10.0)
    parser.add_argument("--distance-m", type=float, default=10.0)
    parser.add_argument("--source-step-s", type=float, default=0.1)
    parser.add_argument("--pss-distance-step-m", type=float, default=0.25)
    parser.add_argument("--declared-vapour-nh3-kg", type=float, required=True)
    parser.add_argument("--variable", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.declared_vapour_nh3_kg <= 0.0:
        raise ValueError("declared vapour NH3 mass must be positive")
    if args.until_s <= 0.0 or args.distance_m < 0.0:
        raise ValueError("until and distance must be nonnegative/positive")

    case, er1, inputs = load_case(variable=args.variable)
    scope = NH3VaporScope(NH3PhaseHandoff(
        vapor_nh3_kg=args.declared_vapour_nh3_kg,
        airborne_liquid_nh3_kg=0.0,
        captured_liquid_nh3_kg=0.0,
        enthalpy_reference=LEGACY_ENTHALPY_REFERENCE,
        density_reference=LEGACY_DENSITY_REFERENCE,
    ))
    started = time.perf_counter()
    model = VaporNH3CausalReceptor(
        case, er1=er1, scope=scope, source_step_s=args.source_step_s,
        pss_distance_step_m=args.pss_distance_step_m,
    )
    model.advance_to(args.until_s)
    result = model.sample_now(distance_m=args.distance_m)
    audit = model.audit()
    payload = {
        "status": "VAPOR_NH3_LOCAL_PSS_CANDIDATE_NOT_RECEPTOR_VALIDATED",
        "requested": vars(args) | {"output": str(args.output)},
        "input_sha256": inputs,
        "model_sha256": sha256(HERE / "nh3_vapor_causal_receptor.py"),
        "phase_contract_sha256": sha256(REPOSITORY / "candidates/time_local_observer_20261025/v40_local_packet_native_pss/nh3_phase_contract.py"),
        "result": result,
        "audit": audit,
        "elapsed_s": time.perf_counter() - started,
        "qualification": {
            "dense_gas_concentration": False,
            "sensor_or_detector": False,
            "aerosol_or_liquid_nh3": False,
            "independent_receptor_benchmark": False,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(json_ready(payload), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(payload["status"], args.output, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
