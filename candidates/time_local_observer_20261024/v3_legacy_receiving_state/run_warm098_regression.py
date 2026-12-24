"""Run full/narrow legacy-state regressions and a source-plus-ambient ledger test."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from legacy_receiving_state import ComponentInventory, LegacyReceivingAdapter, ReceivingFailure, warm098_node_regression

HERE = Path(__file__).resolve().parent


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--contract", required=True, type=Path)
    parser.add_argument("--output", default=HERE / "warm098_legacy_receiving_result.json", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    contract = json.loads(args.contract.read_text(encoding="utf-8"))
    with np.load(contract["source_arrays"]) as z:
        temp = z["temp"].copy()
        rate, wc, h = z["rate"].copy(), z["wc"].copy(), z["enthalpy"].copy()
    # This node-record min/max bracket is a regression envelope only, not a
    # transferable temperature closure for a new scenario.
    full = warm098_node_regression(args.contract, lower_k=float(temp.min()) - 1.0, upper_k=max(float(temp.max()) + 1.0, contract["ambient"]["tamb"] + 1.0))
    narrow = warm098_node_regression(args.contract, lower_k=contract["gas"]["temp"], upper_k=contract["ambient"]["tamb"])
    adapter = LegacyReceivingAdapter.from_contract(args.contract)
    index = int(np.flatnonzero(rate > 0)[0])
    source = adapter.source_node_inventory(nh3_rate_kg_s=float(rate[index]), wc=float(wc[index]), enthalpy_j_kg_mixture=float(h[index]))
    ambient_mass = source.mixture_kg
    ambient = ComponentInventory(0.0, ambient_mass / (1.0 + adapter.ambient.humid), ambient_mass * adapter.ambient.humid / (1.0 + adapter.ambient.humid), 0.0)
    mixed = adapter.add(source, ambient)
    mixed_state = adapter.state(mixed, lower_k=float(temp.min()) - 1.0, upper_k=contract["ambient"]["tamb"] + 1.0)
    payload = {
        "scope": "LegacyBackend/Thermo receiving-state regression only; no new EOS and no transport, gravity current, entrainment, phase-resolved NH3-water physics, momentum or external validation.",
        "full_recorded_temperature_envelope_regression": full,
        "narrow_default_gas_to_ambient_bracket_failure_preserved": narrow,
        "source_plus_ambient_mixing": {
            "source_inventory": source.__dict__, "ambient_inventory": ambient.__dict__, "mixed_inventory": mixed.__dict__,
            "result": mixed_state.__dict__ if not isinstance(mixed_state, ReceivingFailure) else mixed_state.__dict__,
            "component_mass_residual_kg": mixed.mixture_kg - source.mixture_kg - ambient.mixture_kg,
            "reference_heat_residual_j": mixed.legacy_reference_heat_j - source.legacy_reference_heat_j - ambient.legacy_reference_heat_j,
        },
        "qualifications": ["Full bracket derives from stored warm098 node temperatures and is only a reconstruction envelope.", "A receiving state is not an approved NH3-water absorption/phase model.", "No gravity-current or entrainment integration has been coupled."],
        "hashes": {"legacy_receiving_state.py": sha(HERE / "legacy_receiving_state.py"), "run_warm098_regression.py": sha(Path(__file__))},
    }
    args.output.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
