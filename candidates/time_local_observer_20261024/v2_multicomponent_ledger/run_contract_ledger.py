"""Run a warm098 contract audit without modifying its source arrays."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from legacy_contract_ledger import CausalSourcePacketLedger, LegacyContractSource

HERE = Path(__file__).resolve().parent


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--contract", required=True, type=Path)
    parser.add_argument("--packet-dt-s", type=float, default=60.0)
    parser.add_argument("--output", type=Path, default=HERE / "warm098_ledger_result.json")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    source = LegacyContractSource.from_contract(args.contract)
    ledger = CausalSourcePacketLedger(source, args.packet_dt_s)
    midpoint = min(7200.0, source.end_s)
    ledger.advance_to(midpoint)
    prefix = ledger.ledger()
    ledger.advance_to(source.end_s)
    final = ledger.ledger()
    contract = json.loads(args.contract.read_text(encoding="utf-8"))
    target = contract["integrals"]
    emitted = final["emitted"]
    comparison = {
        "nh3_mass_kg": emitted["nh3_kg"] - target["nh3_mass_kg"],
        "mixture_mass_kg": emitted["mixture_kg"] - target["mixture_mass_kg"],
        "mixture_reference_enthalpy_J": emitted["legacy_reference_heat_j"] - target["mixture_reference_enthalpy_J"],
    }
    payload = {
        "scope": "Read-only prescribed-source component/reference-heat ledger. No EOS, density, gravity current, entrainment or concentration prediction.",
        "source_provenance": source.provenance,
        "packet_dt_s": args.packet_dt_s,
        "prefix_ledger_at_s": prefix,
        "final_ledger": final,
        "against_contract_integrals": comparison,
        "component_closure": "mixture = NH3 + dry_air + apparent_water; water is contract humidity reconstruction, not verified phase-resolved injection",
        "qualifications": ["Legacy reference heat retained only as a ledger quantity; no absolute EOS enthalpy conversion.", "No extrapolation beyond source record.", "No physical transport or NH3 dispersion validation."],
        "hashes": {"legacy_contract_ledger.py": sha(HERE / "legacy_contract_ledger.py"),
                   "run_contract_ledger.py": sha(Path(__file__))},
    }
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
