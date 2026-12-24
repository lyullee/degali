from recipient_admission_contract_v1 import RecipientInterfaceProfile, admit_finite_carrier_packet


def _packet():
    return {"schema": "actual-source-finite-carrier-recipient-packet/v3",
            "status": "UNQUALIFIED_ENERGY_CLOSED_RECIPIENT_PACKET_READY_FOR_CAPABILITY_NEGOTIATION",
            "recipient_nh3_gas_mass_kg": 2.0, "recipient_residual_liquid_nh3_mass_kg": 0.0,
            "recipient_dry_air_mass_kg": 4.0, "recipient_phase_reference_enthalpy_J": 123.0,
            "evaluation_time_s": 7.0, "source_kinetic_energy_J_pending_resolution": 5.0}


def _handoff():
    return {"handoff_time_s": 7.0, "position_m": [1., 2., 3.], "velocity_m_s": [4., 0., 0.],
            "momentum_kg_m_s": [24., 0., 0.], "projected_area_m2": 0.2,
            "horizontal_second_moment_m2": 0.3, "vertical_second_moment_m2": 0.1,
            "phase_reference_id": "dry-cp-v1", "water_mass_kg": 0.0,
            "receiver_nh3_gas_mass_kg": 2.0, "receiver_dry_air_mass_kg": 4.0,
            "receiver_phase_reference_enthalpy_J": 123.0,
            "kinetic_energy_resolution": "resolved_in_separate_trajectory_ledger",
            "coordinate_reference": "plant-local-ENU"}


def _receiver(**updates):
    base = dict(receiver_id="independent-dry-all-gas-adapter", accepts_absolute_clock=True,
                accepts_dry_air_mass=True, accepts_all_gas_only=True, accepts_vector_momentum=True,
                accepts_geometry_moments=True, phase_reference_id="dry-cp-v1")
    base.update(updates); return RecipientInterfaceProfile(**base)


def test_current_packet_without_spatial_extension_is_withheld():
    out = admit_finite_carrier_packet(packet=_packet(), declared_handoff={}, receiver=_receiver())
    assert out["status"] == "WITHHELD_SPATIAL_MOMENTUM_OR_REFERENCE_LEDGER_MISSING"


def test_all_gas_dry_packet_with_controls_is_admitted_but_unqualified():
    out = admit_finite_carrier_packet(packet=_packet(), declared_handoff=_handoff(), receiver=_receiver())
    assert out["recipient_admitted"] and not out["recipient_qualified"]
    assert all(out["conservation_controls"].values())


def test_legacy_humidity_and_origin_reset_are_withheld():
    wet = admit_finite_carrier_packet(packet=_packet(), declared_handoff=_handoff(), receiver=_receiver(legacy_humidity_basis=True))
    assert wet["status"] == "WITHHELD_WET_OR_LEGACY_HUMIDITY_REFERENCE"
    reset = _handoff(); reset["handoff_time_s"] = 0.0
    out = admit_finite_carrier_packet(packet=_packet(), declared_handoff=reset, receiver=_receiver())
    assert out["status"] == "WITHHELD_CLOCK_ORIGIN_RESET_OR_POSTHANDOFF_EVOLUTION"
