"""Audit v40 fixture phase capability; does not run or alter native transport."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STUDY = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
SOURCE = STUDY / "results" / "ress_revision_20261023" / "causal_native_source_candidate"
sys.path[:0] = [str(HERE), str(SOURCE), str(SOURCE / "degadisx_pkg")]
from nh3_phase_contract import NH3PhaseHandoff, UnsupportedNH3Phase
from run_causal_native_source_experiment import load_case

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    case, _er1, inputs = load_case(variable=False)
    fracv = list(map(float, case.source.fracv))
    thermo = SOURCE / "degadisx_pkg" / "degadisx" / "core" / "thermo.py"
    causal = SOURCE / "causal_native_source.py"
    # Regression: a nonzero airborne liquid is rejected, not set to zero,
    # relabelled as water, or marked pass because another liquid is captured.
    rejected = False
    try:
        NH3PhaseHandoff(1.0, .01, .99, "legacy_ambient_mixture_J_per_kg", "legacy_contaminant_gas_source_state").assess_legacy_pss()
    except UnsupportedNH3Phase:
        rejected = True
    gas_unmapped = NH3PhaseHandoff(1.0, 0.0, 0.0, "coolprop_absolute_J_per_kg", "coolprop_TP_gas").assess_legacy_pss()
    result = {
        "schema": "nh3-legacy-pss-phase-capability-audit/v1",
        "candidate": "v40 local packet native PSS",
        "native_thermo_backend": "legacy (fixed by CausalNativeSource)",
        "fixture_fracv_nonzero_count": sum(x != 0.0 for x in fracv),
        "fixture_fracv_values": sorted(set(fracv)),
        "fixture_phase_status": "WITHHELD_NH3_PHASE_AND_ENTHALPY_REFERENCE_UNDECLARED",
        "reason": "fracv field is not an NH3 liquid/aerosol mass contract and legacy thermo has no distinct liquid-NH3 transport phase",
        "required_for_any_gas_only_bridge": ["declared vapor-NH3 mass", "legacy ambient-mixture enthalpy conversion", "legacy contaminant-gas density/source-state conversion"],
        "captured_liquid_note": "all-liquid-captured is not selected or treated as a PSS pass; it requires a separate pool/evaporation route",
        "airborne_liquid_rejection_regression": rejected,
        "gas_only_unmapped_reference_status": gas_unmapped["status"],
        "source_hashes": {str(thermo): sha(thermo), str(causal): sha(causal)},
        "input_hashes": inputs,
        "promotion": "WITHHELD; v40 numerical packet closure does not establish NH3 multiphase physical applicability",
    }
    (HERE / "nh3_phase_contract_audit.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))
    if not rejected: raise SystemExit("liquid rejection regression failed")

if __name__ == "__main__": main()
