"""Local conservation, exact-entry, and x-step controls for the new reference."""
from __future__ import annotations

import json
from pathlib import Path

from saturated_entry_finite_carrier_reference import (
    SaturatedEntryFiniteCarrierReference,
    admit_saturated_flash_entrained_bin,
)


HERE = Path(__file__).resolve().parent
OUT = HERE / "saturated_entry_local_control_audit.json"
BASE = dict(pressure_Pa=101325.0, diameter_m=5e-4,
            dry_air_mass_kg=5e-6, gas_temperature_K=300.0)


def run(max_fraction_step: float) -> dict:
    result = SaturatedEntryFiniteCarrierReference(**BASE).run(
        until_s=0.02, rtol=2.5e-9, max_fraction_step=max_fraction_step)
    return {"max_fraction_step": max_fraction_step, "status": result["status"],
            "terminal_reason": result["terminal_reason"], "final": result["final"],
            "total_enthalpy_residual_J": result["total_enthalpy_residual_J"],
            "total_enthalpy_residual_normalized": result["total_enthalpy_residual_normalized"],
            "accepted_fraction_steps": result["accepted_fraction_steps"],
            "temperature_nudge_applied": result["temperature_nudge_applied"],
            "dry_air_mass_change_kg": result["final"]["dry_air_mass_kg"] - result["initial"]["dry_air_mass_kg"]}


def main() -> None:
    controls = [run(step) for step in (2e-3, 1e-3, 5e-4, 1e-4)]
    model = SaturatedEntryFiniteCarrierReference(**BASE)
    flash_fixture = {"vapour_kg": 0.05,
                     "vapour_enthalpy_J": 0.05 * model.nh3_low_pressure_caloric_enthalpy_J_kg(280.0),
                     "entrained_liquid_kg": 0.4,
                     "entrained_liquid_enthalpy_J": 0.4 * model.liquid_interface(model.tsat_K)["h_l"],
                     "temperature_K": model.tsat_K}
    admitted = admit_saturated_flash_entrained_bin(
        flash_fixture, pressure_Pa=BASE["pressure_Pa"], diameter_m=BASE["diameter_m"],
        dry_air_mass_per_unit_kg=BASE["dry_air_mass_kg"], gas_temperature_K=BASE["gas_temperature_K"],
        carrier_allocation_id="local-explicit-fixture", primary_vapour_allocation_id="local-explicit-primary-fixture",
    )
    he_base = SaturatedEntryFiniteCarrierReference(**{**BASE, "dry_air_mass_kg": 1e-8})
    he_reference = he_base.homogeneous_equilibrium_liquid_state()
    he_fast = SaturatedEntryFiniteCarrierReference(**{**BASE, "dry_air_mass_kg": 1e-8,
                                                       "mass_transfer_multiplier": 100.0,
                                                       "heat_transfer_multiplier": 100.0}).run(
        until_s=0.1, max_fraction_step=2e-3, equilibrium_temperature_tolerance_K=1e-3)
    tail_controls = []
    for epsilon in (1e-6, 1e-8):
        tail_controls.append(SaturatedEntryFiniteCarrierReference(
            **{**BASE, "dry_air_mass_kg": 1e-6, "mass_transfer_multiplier": 1000.0,
               "heat_transfer_multiplier": 1000.0}).run(
            until_s=0.2, max_fraction_step=2e-3, tail_liquid_fraction=epsilon))
    OUT.write_text(json.dumps({
        "candidate": "exact-saturated-entry finite-carrier released-fraction reference",
        "controls": controls, "flash_fixture_admission": admitted,
        "he_limit_control": {"reference": he_reference, "rapid_transfer": he_fast,
                             "released_fraction_difference": he_fast["final"]["released_fraction"] - he_reference["released_fraction"],
                             "liquid_temperature_difference_K": he_fast["final"]["liquid_temperature_K"] - he_reference["common_temperature_K"]},
        "finite_extinction_tail_controls": tail_controls,
        "scope": [
            "Exact T_sat(P) is retained at initialization; no temperature nudge.",
            "Analytic endpoint assumes inverse mass rate and heat-per-mass vanish at x=0 under this closure.",
            "HE comparison is an internal limiting-behaviour control following HSE R1003, not independent physical validation.",
            "Finite-extinction tail is admitted only after all-gas HE branch classification and is a local-asymptotic numerical closure.",
            "Dry-air mass per unit is explicit. No entrainment, air allocation, water, condensation, VLE, nozzle, plume, PSS handoff, recipient, or physical-validation claim.",
        ],
    }, indent=2, sort_keys=True, allow_nan=False), encoding="utf-8")
    print(OUT)


if __name__ == "__main__":
    main()
