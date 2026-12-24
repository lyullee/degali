"""Frozen v2 source→cohort energy contract; it does not call a recipient solver.

Unlike v1, this candidate proves the source stagnation ledger, source component
mapping, externally allocated-air ledger, and finite-cohort phase-reference
enthalpy closure before an unqualified packet can be emitted.  Latent transfer
is an optional *internal diagnostic* and is never added again to a phase-state
enthalpy total.
"""
from __future__ import annotations

from dataclasses import asdict
import math
from typing import Any

from actual_source_cohort_recipient_contract import ActualFlashBin, CohortRecipientContractError, RecipientCapabilities, _final_phase_masses, _finite_result_time
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference


def _close(a: float, b: float, *, rtol: float = 1e-9) -> bool:
    return abs(a - b) <= rtol * max(abs(a), abs(b), 1.0)


def validate_source_stagnation_energy(source: ActualFlashBin) -> dict[str, float]:
    source.validate()
    static = source.primary_vapour_enthalpy_J + source.entrained_liquid_enthalpy_J + source.captured_liquid_enthalpy_J
    reconstructed = static + source.kinetic_energy_J
    if not _close(reconstructed, source.stagnation_energy_J):
        raise CohortRecipientContractError("WITHHELD_SOURCE_STAGNATION_ENERGY_CLOSURE")
    return {"source_static_phase_reference_enthalpy_J": static, "source_kinetic_energy_J_pending_resolution": source.kinetic_energy_J, "source_stagnation_energy_J": source.stagnation_energy_J, "source_stagnation_energy_residual_J": source.stagnation_energy_J - reconstructed}


def make_unqualified_recipient_packet_v2(*, source: ActualFlashBin, model: SaturatedEntryFiniteCarrierReference, cohort_result: dict, explicit_air_allocation_id: str, explicit_primary_allocation_id: str, evaluation_time_s: float, internal_latent_transfer_diagnostic_J: float | None, capabilities: RecipientCapabilities) -> dict[str, Any]:
    """Return an energy-closed but still unqualified packet, otherwise withhold.

    The phase reference enthalpies are the recipient state ledger.  The latent
    number, if available, is a diagnostic of internal interface transfer and
    is intentionally excluded from both source and recipient total-energy sums.
    """
    source_energy = validate_source_stagnation_energy(source)
    if not explicit_air_allocation_id or not explicit_primary_allocation_id:
        raise CohortRecipientContractError("WITHHELD_MISSING_ALLOCATION_IDENTIFIER")
    if not math.isfinite(evaluation_time_s):
        raise CohortRecipientContractError("WITHHELD_EVALUATION_CLOCK")
    if not cohort_result.get("status", "").startswith("COMPLETED"):
        return {"status": "WITHHELD_COHORT_NOT_COMPLETED", "source": asdict(source), "cohort_status": cohort_result.get("status"), "physical_validation": False, "recipient_qualified": False}
    unit_vapour, unit_liquid, unit_generated, unit_primary = _final_phase_masses(model, cohort_result)
    multiplicity = source.entrained_liquid_nh3_mass_kg / model.initial_liquid_mass_kg
    if not math.isfinite(multiplicity) or multiplicity <= 0.0:
        raise CohortRecipientContractError("WITHHELD_COHORT_MULTIPLICITY")
    interface = model.liquid_interface(model.tsat_K)
    expected_entrained_h = multiplicity * model.initial_liquid_mass_kg * interface["h_l"]
    expected_primary_h = multiplicity * model.initial_primary_vapour_enthalpy_J
    expected_primary_m = multiplicity * unit_primary
    if not _close(source.entrained_liquid_enthalpy_J, expected_entrained_h):
        raise CohortRecipientContractError("WITHHELD_SOURCE_ENTRAINED_TO_COHORT_INITIAL_ENTHALPY_MISMATCH")
    if not _close(source.primary_vapour_enthalpy_J, expected_primary_h) or not _close(source.primary_vapour_nh3_mass_kg, expected_primary_m):
        raise CohortRecipientContractError("WITHHELD_SOURCE_PRIMARY_TO_COHORT_INITIAL_LEDGER_MISMATCH")
    allocated_air_h = multiplicity * model.dry_air_mass_kg * model.pure_air_caloric_enthalpy_J_kg(model.air_reference_temperature_K)
    cohort_initial_h = multiplicity * model.initial_total_enthalpy_J
    mapped_initial_h = source.entrained_liquid_enthalpy_J + source.primary_vapour_enthalpy_J + allocated_air_h
    if not _close(cohort_initial_h, mapped_initial_h):
        raise CohortRecipientContractError("WITHHELD_COHORT_INITIAL_ENERGY_CLOSURE")
    elapsed = _finite_result_time(cohort_result); handoff_time = source.generation_mid_time_s + elapsed
    if abs(evaluation_time_s - handoff_time) > 1e-9 * max(abs(handoff_time), 1.0):
        return {"status": "WITHHELD_POST_COHORT_EVOLUTION_UNMODELED", "source": asdict(source), "generation_mid_time_s": source.generation_mid_time_s, "finite_carrier_elapsed_time_s": elapsed, "proposed_handoff_time_s": handoff_time, "requested_evaluation_time_s": evaluation_time_s, "physical_validation": False, "recipient_qualified": False}
    final = cohort_result["final"]
    gas_h = multiplicity * model.gas_enthalpy_J(unit_vapour, float(final["gas_temperature_K"]))
    liquid_h = 0.0 if unit_liquid == 0.0 else multiplicity * unit_liquid * model.liquid_interface(float(final["liquid_temperature_K"]))["h_l"]
    phase_reference_h = gas_h + liquid_h
    if not _close(phase_reference_h, cohort_initial_h):
        raise CohortRecipientContractError("WITHHELD_COHORT_FINAL_PHASE_REFERENCE_ENERGY_CLOSURE")
    if cohort_result.get("total_enthalpy_residual_J") is not None and abs(float(cohort_result["total_enthalpy_residual_J"])) > 1e-8:
        raise CohortRecipientContractError("WITHHELD_COHORT_REPORTED_ENTHALPY_RESIDUAL")
    gas = multiplicity * unit_vapour; liquid = multiplicity * unit_liquid; dry_air = multiplicity * model.dry_air_mass_kg
    if not _close(gas + liquid, source.primary_vapour_nh3_mass_kg + source.entrained_liquid_nh3_mass_kg):
        raise CohortRecipientContractError("WITHHELD_COHORT_TO_RECIPIENT_NH3_MASS_CLOSURE")
    required = capabilities.accepts_nh3_gas_mass and capabilities.accepts_dry_air_mass and capabilities.accepts_sensible_enthalpy_ledger and capabilities.accepts_absolute_clock
    if liquid > 0.0: required = required and capabilities.accepts_residual_liquid_nh3_mass
    status = "UNQUALIFIED_ENERGY_CLOSED_RECIPIENT_PACKET_READY_FOR_CAPABILITY_NEGOTIATION" if required else "WITHHELD_RECIPIENT_CAPABILITY_OR_PHASE_MISMATCH"
    return {"status": status, "schema": "actual-source-finite-carrier-recipient-packet/v2", "source": asdict(source), "source_energy": source_energy, "generation_mid_time_s": source.generation_mid_time_s, "finite_carrier_elapsed_time_s": elapsed, "evaluation_time_s": evaluation_time_s, "post_cohort_evolution_seconds": 0.0, "explicit_air_allocation_id": explicit_air_allocation_id, "explicit_primary_allocation_id": explicit_primary_allocation_id, "cohort_multiplicity": multiplicity, "source_to_cohort_initial_phase_reference_enthalpy_J": source.entrained_liquid_enthalpy_J + source.primary_vapour_enthalpy_J, "externally_allocated_dry_air_reference_enthalpy_J": allocated_air_h, "cohort_initial_reference_enthalpy_J": cohort_initial_h, "recipient_nh3_gas_mass_kg": gas, "recipient_residual_liquid_nh3_mass_kg": liquid, "recipient_dry_air_mass_kg": dry_air, "recipient_phase_reference_enthalpy_J": phase_reference_h, "internal_latent_transfer_diagnostic_J": internal_latent_transfer_diagnostic_J, "latent_diagnostic_included_in_source_or_recipient_energy_sum": False, "source_captured_liquid_nh3_mass_kg_not_in_cohort": source.captured_liquid_nh3_mass_kg, "source_kinetic_energy_J_pending_resolution": source.kinetic_energy_J, "capabilities": asdict(capabilities), "carrier_air_mass_predicted": False, "no_gas_substitution_for_residual_liquid": True, "recipient_qualified": False, "physical_validation": False, "scope": "Energy/mass/clock contract only; no recipient solver execution, kinetic conversion, post-cohort evolution, condensation, or validation."}
