import pytest

from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference
from actual_source_cohort_recipient_contract import ActualFlashBin, RecipientCapabilities, make_unqualified_recipient_packet


def _case():
    model = SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.0, diameter_m=200e-6, dry_air_mass_kg=2e-10, gas_temperature_K=300.0)
    multiplicity = 3.0
    source = ActualFlashBin("synthetic-ledger", 7, 4.0, 4.2, multiplicity * model.initial_liquid_mass_kg, 0.0, 0.0, 0.0, multiplicity * model.initial_liquid_mass_kg, multiplicity * model.initial_liquid_mass_kg * model.liquid_interface(model.tsat_K)["h_l"], 0.0, 0.0, 0.0)
    result = {"status": "COMPLETED_SYNTHETIC_CONTRACT_ONLY", "final": {"time_s": 2.0, "vapour_nh3_mass_kg": model.initial_liquid_mass_kg, "liquid_mass_kg": 0.0, "generated_vapour_nh3_mass_kg": model.initial_liquid_mass_kg, "primary_vapour_nh3_mass_kg": 0.0, "gas_temperature_K": 300.0, "liquid_temperature_K": None}}
    caps = RecipientCapabilities(True, True, True, True, True, True)
    return model, source, result, caps


def test_packet_requires_explicit_latent_ledger_and_exact_clock():
    model, source, result, caps = _case()
    missing = make_unqualified_recipient_packet(source=source, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=6.1, integrated_interface_latent_energy_J=None, capabilities=caps)
    assert missing["status"] == "WITHHELD_MISSING_EXPLICIT_LATENT_ENERGY_LEDGER"
    late = make_unqualified_recipient_packet(source=source, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=600.0, integrated_interface_latent_energy_J=0.0, capabilities=caps)
    assert late["status"] == "WITHHELD_POST_COHORT_EVOLUTION_UNMODELED"


def test_packet_preserves_phase_mass_and_no_zero_gas_substitution():
    model, source, result, caps = _case()
    packet = make_unqualified_recipient_packet(source=source, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=6.1, integrated_interface_latent_energy_J=0.0, capabilities=caps)
    assert packet["status"].startswith("UNQUALIFIED")
    assert packet["recipient_nh3_gas_mass_kg"] > 0.0
    assert packet["recipient_residual_liquid_nh3_mass_kg"] == 0.0
    assert packet["no_gas_substitution_for_residual_liquid"] is True
