"""Strict, unqualified packet contract from actual flash bins to a recipient.

The contract is deliberately an accounting boundary, not a PSS/plume handoff.
It makes source generation time, finite-carrier clock time, air allocation,
phase masses, and unresolved latent-energy ledger explicit.  A missing ledger
or unsupported residual liquid is withheld; it is never replaced by zero gas.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import math
from typing import Any

from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference


class CohortRecipientContractError(ValueError):
    pass


@dataclass(frozen=True)
class ActualFlashBin:
    source_id: str
    bin_index: int
    generation_start_time_s: float
    generation_end_time_s: float
    total_nh3_mass_kg: float
    stagnation_energy_J: float
    primary_vapour_nh3_mass_kg: float
    primary_vapour_enthalpy_J: float
    entrained_liquid_nh3_mass_kg: float
    entrained_liquid_enthalpy_J: float
    captured_liquid_nh3_mass_kg: float
    captured_liquid_enthalpy_J: float
    kinetic_energy_J: float

    def validate(self) -> None:
        numbers = tuple(asdict(self).values())[2:]
        if not self.source_id or self.bin_index < 0 or not all(math.isfinite(float(v)) for v in numbers):
            raise CohortRecipientContractError("WITHHELD_SOURCE_BIN_CONTRACT_NONFINITE")
        if not self.generation_end_time_s > self.generation_start_time_s:
            raise CohortRecipientContractError("WITHHELD_SOURCE_BIN_CLOCK")
        if min(self.total_nh3_mass_kg, self.primary_vapour_nh3_mass_kg, self.entrained_liquid_nh3_mass_kg, self.captured_liquid_nh3_mass_kg, self.kinetic_energy_J) < 0.0:
            raise CohortRecipientContractError("WITHHELD_SOURCE_BIN_NEGATIVE_LEDGER")
        mass = self.primary_vapour_nh3_mass_kg + self.entrained_liquid_nh3_mass_kg + self.captured_liquid_nh3_mass_kg
        if abs(mass - self.total_nh3_mass_kg) > 1e-10 * max(self.total_nh3_mass_kg, 1.0):
            raise CohortRecipientContractError("WITHHELD_SOURCE_BIN_MASS_CLOSURE")

    @property
    def generation_mid_time_s(self) -> float:
        return (self.generation_start_time_s + self.generation_end_time_s) / 2.0


@dataclass(frozen=True)
class RecipientCapabilities:
    accepts_nh3_gas_mass: bool
    accepts_residual_liquid_nh3_mass: bool
    accepts_dry_air_mass: bool
    accepts_sensible_enthalpy_ledger: bool
    accepts_latent_energy_ledger: bool
    accepts_absolute_clock: bool


def _finite_result_time(result: dict) -> float:
    tail = result.get("tail")
    if tail is not None and "liquid_extinction_time_s" in tail:
        return float(tail["liquid_extinction_time_s"])
    final = result.get("final")
    if not final or final.get("time_s") is None:
        raise CohortRecipientContractError("WITHHELD_COHORT_RESULT_CLOCK")
    return float(final["time_s"])


def _final_phase_masses(model: SaturatedEntryFiniteCarrierReference, result: dict) -> tuple[float, float, float, float]:
    final = result.get("final")
    if not final:
        raise CohortRecipientContractError("WITHHELD_COHORT_RESULT_FINAL_STATE")
    for key in ("vapour_nh3_mass_kg", "liquid_mass_kg", "generated_vapour_nh3_mass_kg", "primary_vapour_nh3_mass_kg"):
        if key not in final or not math.isfinite(float(final[key])) or float(final[key]) < 0.0:
            raise CohortRecipientContractError("WITHHELD_COHORT_PHASE_LEDGER")
    if abs(float(final["primary_vapour_nh3_mass_kg"]) - model.initial_primary_vapour_nh3_mass_kg) > 1e-12 * max(model.initial_primary_vapour_nh3_mass_kg, 1.0):
        raise CohortRecipientContractError("WITHHELD_COHORT_PRIMARY_VAPOUR_LEDGER")
    return tuple(float(final[key]) for key in ("vapour_nh3_mass_kg", "liquid_mass_kg", "generated_vapour_nh3_mass_kg", "primary_vapour_nh3_mass_kg"))


def make_unqualified_recipient_packet(*, source: ActualFlashBin, model: SaturatedEntryFiniteCarrierReference, cohort_result: dict, explicit_air_allocation_id: str, explicit_primary_allocation_id: str, evaluation_time_s: float, integrated_interface_latent_energy_J: float | None, capabilities: RecipientCapabilities) -> dict[str, Any]:
    """Build a packet only when clocks and ledgers are explicit.

    ``evaluation_time_s`` is an absolute source-clock time.  This candidate
    does not advance a post-cohort gas cloud, so evaluation must equal the
    finite-carrier handoff time.  It intentionally cannot turn a 0.01/0.1 s
    equal-age diagnostic into a 600 s source result.
    """
    source.validate()
    if not explicit_air_allocation_id or not explicit_primary_allocation_id:
        raise CohortRecipientContractError("WITHHELD_MISSING_ALLOCATION_IDENTIFIER")
    if not math.isfinite(evaluation_time_s):
        raise CohortRecipientContractError("WITHHELD_EVALUATION_CLOCK")
    if not cohort_result.get("status", "").startswith("COMPLETED"):
        return {"status": "WITHHELD_COHORT_NOT_COMPLETED", "source": asdict(source), "cohort_status": cohort_result.get("status"), "cohort_terminal_reason": cohort_result.get("terminal_reason"), "physical_validation": False, "recipient_qualified": False}
    unit_vapour, unit_liquid, unit_generated, unit_primary = _final_phase_masses(model, cohort_result)
    multiplicity = source.entrained_liquid_nh3_mass_kg / model.initial_liquid_mass_kg
    if not math.isfinite(multiplicity) or multiplicity <= 0.0:
        raise CohortRecipientContractError("WITHHELD_COHORT_MULTIPLICITY")
    expected_primary = unit_primary * multiplicity
    if abs(expected_primary - source.primary_vapour_nh3_mass_kg) > 1e-9 * max(source.primary_vapour_nh3_mass_kg, 1.0):
        raise CohortRecipientContractError("WITHHELD_PRIMARY_ALLOCATION_MASS_MISMATCH")
    cohort_elapsed = _finite_result_time(cohort_result)
    handoff_time = source.generation_mid_time_s + cohort_elapsed
    if abs(evaluation_time_s - handoff_time) > 1e-9 * max(abs(handoff_time), 1.0):
        return {"status": "WITHHELD_POST_COHORT_EVOLUTION_UNMODELED", "source": asdict(source), "generation_mid_time_s": source.generation_mid_time_s, "finite_carrier_elapsed_time_s": cohort_elapsed, "proposed_handoff_time_s": handoff_time, "requested_evaluation_time_s": evaluation_time_s, "physical_validation": False, "recipient_qualified": False}
    if integrated_interface_latent_energy_J is None or not math.isfinite(integrated_interface_latent_energy_J):
        return {"status": "WITHHELD_MISSING_EXPLICIT_LATENT_ENERGY_LEDGER", "source": asdict(source), "generation_mid_time_s": source.generation_mid_time_s, "finite_carrier_elapsed_time_s": cohort_elapsed, "evaluation_time_s": evaluation_time_s, "physical_validation": False, "recipient_qualified": False}
    gas = unit_vapour * multiplicity; liquid = unit_liquid * multiplicity; generated = unit_generated * multiplicity
    dry_air = model.dry_air_mass_kg * multiplicity
    gas_h = model.gas_enthalpy_J(unit_vapour, float(cohort_result["final"]["gas_temperature_K"])) * multiplicity
    liquid_h = 0.0 if liquid == 0.0 else liquid * model.liquid_interface(float(cohort_result["final"]["liquid_temperature_K"]))["h_l"]
    mass_residual = (source.primary_vapour_nh3_mass_kg + source.entrained_liquid_nh3_mass_kg) - (gas + liquid)
    if abs(mass_residual) > 1e-9 * max(source.entrained_liquid_nh3_mass_kg + source.primary_vapour_nh3_mass_kg, 1.0):
        raise CohortRecipientContractError("WITHHELD_COHORT_TO_RECIPIENT_MASS_CLOSURE")
    required = capabilities.accepts_nh3_gas_mass and capabilities.accepts_dry_air_mass and capabilities.accepts_sensible_enthalpy_ledger and capabilities.accepts_latent_energy_ledger and capabilities.accepts_absolute_clock
    if liquid > 0.0: required = required and capabilities.accepts_residual_liquid_nh3_mass
    status = "UNQUALIFIED_RECIPIENT_PACKET_READY_FOR_CAPABILITY_NEGOTIATION" if required else "WITHHELD_RECIPIENT_CAPABILITY_OR_PHASE_MISMATCH"
    return {"status": status, "schema": "actual-source-finite-carrier-recipient-packet/v1", "source": asdict(source), "source_generation_interval_s": [source.generation_start_time_s, source.generation_end_time_s], "generation_mid_time_s": source.generation_mid_time_s, "finite_carrier_elapsed_time_s": cohort_elapsed, "evaluation_time_s": evaluation_time_s, "post_cohort_evolution_seconds": 0.0, "explicit_air_allocation_id": explicit_air_allocation_id, "explicit_primary_allocation_id": explicit_primary_allocation_id, "cohort_multiplicity": multiplicity, "recipient_nh3_gas_mass_kg": gas, "recipient_residual_liquid_nh3_mass_kg": liquid, "recipient_dry_air_mass_kg": dry_air, "generated_nh3_vapour_mass_kg": generated, "source_captured_liquid_nh3_mass_kg_not_in_cohort": source.captured_liquid_nh3_mass_kg, "source_kinetic_energy_J_not_transferred": source.kinetic_energy_J, "recipient_sensible_enthalpy_J": gas_h + liquid_h, "explicit_integrated_interface_latent_energy_J": integrated_interface_latent_energy_J, "cohort_to_recipient_nh3_mass_residual_kg": mass_residual, "capabilities": asdict(capabilities), "no_gas_substitution_for_residual_liquid": True, "carrier_air_mass_predicted": False, "recipient_qualified": False, "physical_validation": False, "scope": "Accounting/capability contract only; no recipient solver call, post-cohort gas evolution, condensation, or field validation."}
