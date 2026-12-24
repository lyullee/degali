"""Generate an auditable local control ledger for the finite-carrier screen.

This is deliberately a numerical/control audit, not a receptor, plume, or
experimental-validation result.  Every carrier-air mass below is a supplied
scenario input, never an inferred quantity.
"""
from __future__ import annotations

import json
from pathlib import Path

from finite_carrier_dry_nh3_air import FiniteCarrierDryNH3Drop, FiniteCarrierScopeError


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "local_control_audit.json"
BASE = {
    "liquid_temperature_K": 220.0,
    "diameter_m": 5.0e-4,
    "gas_temperature_K": 300.0,
    "pressure_Pa": 101325.0,
}


def run_case(*, dry_air_mass_kg: float, dt_s: float, initial_vapour_nh3_mass_kg: float = 0.0) -> dict:
    try:
        model = FiniteCarrierDryNH3Drop(
            **BASE,
            dry_air_mass_kg=dry_air_mass_kg,
            initial_vapour_nh3_mass_kg=initial_vapour_nh3_mass_kg,
        )
        result = model.run(until_s=0.02, maximum_dt_s=dt_s)
        final = result.get("final", result.get("last_valid"))
        return {
            "status": result["status"],
            "reason": result.get("reason"),
            "input": {**BASE, "dry_air_mass_kg": dry_air_mass_kg,
                      "initial_vapour_nh3_mass_kg": initial_vapour_nh3_mass_kg,
                      "maximum_dt_s": dt_s, "until_s": 0.02},
            "n_steps": len(result["rows"]),
            "final": final,
            "enthalpy_residual_J": result.get("total_enthalpy_residual_J"),
            "dry_air_mass_change_kg": final["dry_air_mass_kg"] - dry_air_mass_kg,
            "recipient_qualified": result["recipient_qualified"],
            "physical_validation": result["physical_validation"],
        }
    except FiniteCarrierScopeError as exc:
        return {"status": "WITHHELD_AT_INITIALIZATION", "reason": str(exc),
                "input": {**BASE, "dry_air_mass_kg": dry_air_mass_kg,
                          "initial_vapour_nh3_mass_kg": initial_vapour_nh3_mass_kg,
                          "maximum_dt_s": dt_s, "until_s": 0.02}}


def main() -> None:
    inventory = [run_case(dry_air_mass_kg=mass, dt_s=5e-4)
                 for mass in (1e-6, 5e-6, 2e-5)]
    timestep = [run_case(dry_air_mass_kg=5e-6, dt_s=step)
                for step in (2e-3, 1e-3, 5e-4)]
    saturation_gate = run_case(dry_air_mass_kg=1e-9, dt_s=5e-4,
                               initial_vapour_nh3_mass_kg=1e-6)
    ledger = {
        "candidate": "finite dry-air NH3 droplet cohort", "version": "2026-10-25",
        "controls": {"carrier_inventory": inventory, "time_step": timestep,
                     "bulk_saturation_gate": saturation_gate},
        "interpretation_limits": [
            "Explicit dry-air inventory is an input; no entrainment or air-mass prediction.",
            "No water, condensation, flash entry, gas-only PSS recipient handoff, plume, or receptor claim.",
            "Constant-pressure enthalpy closure; pressure/volume dynamics and mixture EOS/VLE are outside scope.",
        ],
    }
    OUT.write_text(json.dumps(ledger, indent=2, sort_keys=True), encoding="utf-8")
    print(OUT)


if __name__ == "__main__":
    main()
