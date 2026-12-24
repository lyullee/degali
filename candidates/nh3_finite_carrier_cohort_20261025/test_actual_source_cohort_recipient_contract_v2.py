import pytest

from actual_source_cohort_recipient_contract import ActualFlashBin, RecipientCapabilities, CohortRecipientContractError
from actual_source_cohort_recipient_contract_v2 import make_unqualified_recipient_packet_v2
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference


def _energy_closed_case():
    scaffold = SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.0, diameter_m=200e-6, dry_air_mass_kg=1e-12, gas_temperature_K=300.0)
    model = SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.0, diameter_m=200e-6, dry_air_mass_kg=200.0 * scaffold.initial_liquid_mass_kg, gas_temperature_K=300.0)
    mult = 3.0; liquid_m = mult * model.initial_liquid_mass_kg; liquid_h = liquid_m * model.liquid_interface(model.tsat_K)["h_l"]
    source = ActualFlashBin("actual-like-energy-ledger", 7, 4.0, 4.2, liquid_m, liquid_h, 0.0, 0.0, liquid_m, liquid_h, 0.0, 0.0, 0.0)
    all_gas_temperature = model._solve_all_vapour_gas_temperature()
    result = {"status": "COMPLETED_SYNTHETIC_CONTRACT_ONLY", "total_enthalpy_residual_J": 0.0, "final": {"time_s": 2.0, "vapour_nh3_mass_kg": model.initial_liquid_mass_kg, "liquid_mass_kg": 0.0, "generated_vapour_nh3_mass_kg": model.initial_liquid_mass_kg, "primary_vapour_nh3_mass_kg": 0.0, "gas_temperature_K": all_gas_temperature, "liquid_temperature_K": None}}
    caps = RecipientCapabilities(True, True, True, True, True, True)
    return model, source, result, caps


@pytest.mark.parametrize("perturbation_J", [1.0, 1_000_000.0])
def test_v1_stagnation_energy_counterexample_is_rejected_by_v2(perturbation_J):
    model, source, result, caps = _energy_closed_case()
    # Mirrors the preserved v1 counterexample: only stagnation energy changes,
    # while phase masses/enthalpies are untouched. v1 emitted the same ready
    # packet for 0, +1, and +1e6 J; v2 must reject both nonzero perturbations.
    bad = ActualFlashBin(**{**source.__dict__, "stagnation_energy_J": source.stagnation_energy_J + perturbation_J})
    with pytest.raises(CohortRecipientContractError, match="STAGNATION_ENERGY"):
        make_unqualified_recipient_packet_v2(source=bad, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=6.1, internal_latent_transfer_diagnostic_J=None, capabilities=caps)


def test_cohort_initial_mapping_perturbation_is_rejected_and_latent_not_summed():
    model, source, result, caps = _energy_closed_case()
    bad = ActualFlashBin(**{**source.__dict__, "entrained_liquid_enthalpy_J": source.entrained_liquid_enthalpy_J + 1.0, "stagnation_energy_J": source.stagnation_energy_J + 1.0})
    with pytest.raises(CohortRecipientContractError, match="ENTRAINED_TO_COHORT"):
        make_unqualified_recipient_packet_v2(source=bad, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=6.1, internal_latent_transfer_diagnostic_J=123.0, capabilities=caps)
    packet = make_unqualified_recipient_packet_v2(source=source, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=6.1, internal_latent_transfer_diagnostic_J=123.0, capabilities=caps)
    assert packet["status"].startswith("UNQUALIFIED_ENERGY_CLOSED")
    assert packet["latent_diagnostic_included_in_source_or_recipient_energy_sum"] is False
    assert packet["source_kinetic_energy_J_pending_resolution"] == 0.0
