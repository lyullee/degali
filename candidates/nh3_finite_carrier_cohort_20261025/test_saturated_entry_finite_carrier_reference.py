from __future__ import annotations

import pytest

from saturated_entry_finite_carrier_reference import (
    SaturatedEntryFiniteCarrierReference,
    SaturatedEntryScopeError,
    admit_saturated_flash_entrained_bin,
)


def candidate(**kwargs):
    values = dict(pressure_Pa=101325.0, diameter_m=5e-4,
                  dry_air_mass_kg=5e-6, gas_temperature_K=300.0)
    values.update(kwargs)
    return SaturatedEntryFiniteCarrierReference(**values)


def test_exact_saturation_is_retained_then_cools_by_analytic_limit_without_nudge():
    model = candidate()
    result = model.run(until_s=0.01, max_fraction_step=1e-4)
    assert result["status"].startswith("COMPLETED")
    assert result["initial"]["liquid_temperature_K"] == model.tsat_K
    assert result["temperature_nudge_applied"] is False
    assert result["final"]["liquid_temperature_K"] < model.tsat_K
    assert result["final"]["vapour_nh3_mass_kg"] > 0.0


def test_finite_carrier_mass_and_total_enthalpy_are_conserved():
    result = candidate().run(until_s=0.1, max_fraction_step=1e-3)
    assert result["final"]["dry_air_mass_kg"] == result["initial"]["dry_air_mass_kg"]
    assert abs(result["total_enthalpy_residual_J"]) < 1e-10
    assert abs(result["total_enthalpy_residual_normalized"]) < 1e-10


def test_saturated_flash_adapter_requires_supplied_carrier_allocation_and_matches_ledger():
    model = candidate()
    row = {"vapour_kg": 0.05,
           "vapour_enthalpy_J": 0.05 * model.nh3_low_pressure_caloric_enthalpy_J_kg(300.0),
           "entrained_liquid_kg": 0.4,
           "entrained_liquid_enthalpy_J": 0.4 * model.liquid_interface(model.tsat_K)["h_l"],
           "temperature_K": model.tsat_K}
    accepted = admit_saturated_flash_entrained_bin(
        row, pressure_Pa=101325.0, diameter_m=5e-4,
        dry_air_mass_per_unit_kg=5e-6, gas_temperature_K=300.0,
        carrier_allocation_id="explicit-test-cell", primary_vapour_allocation_id="explicit-test-primary",
    )
    assert accepted["carrier_air_mass_predicted"] is False
    assert accepted["temperature_nudge_applied"] is False
    with pytest.raises(SaturatedEntryScopeError, match="ENTHALPY_MISMATCH"):
        admit_saturated_flash_entrained_bin(
            {**row, "entrained_liquid_enthalpy_J": row["entrained_liquid_enthalpy_J"] + 1.0},
            pressure_Pa=101325.0, diameter_m=5e-4,
            dry_air_mass_per_unit_kg=5e-6, gas_temperature_K=300.0,
            carrier_allocation_id="explicit-test-cell", primary_vapour_allocation_id="explicit-test-primary",
        )


def test_primary_vapour_energy_is_retained_when_common_gas_temperature_is_solved():
    base = candidate()
    mass = 1e-8
    source_temperature = 280.0
    with_primary = candidate(initial_primary_vapour_nh3_mass_kg=mass,
                             initial_primary_vapour_enthalpy_J=mass * base.nh3_low_pressure_caloric_enthalpy_J_kg(source_temperature))
    assert with_primary.gas_temperature0_K != 300.0
    assert abs(with_primary.gas_enthalpy_J(mass, with_primary.gas_temperature0_K)
               - with_primary.initial_gas_target_enthalpy_J) < 1e-9


def test_primary_gas_temperature_root_uses_temperature_tolerance_at_20_micrometre_scale():
    scaffold = candidate(diameter_m=2e-5, dry_air_mass_kg=1e-12)
    primary_mass = 0.1 * scaffold.initial_liquid_mass_kg
    model = candidate(diameter_m=2e-5, dry_air_mass_kg=1e-12,
                      initial_primary_vapour_nh3_mass_kg=primary_mass,
                      initial_primary_vapour_enthalpy_J=primary_mass * scaffold.nh3_low_pressure_caloric_enthalpy_J_kg(280.0))
    assert model.initial_gas_temperature_root_tolerance_K == 1e-10
    assert abs(model.initial_gas_enthalpy_root_residual_J) < 1e-18


def test_primary_vapour_bulk_gas_supersaturation_is_withheld_without_temperature_nudge():
    scaffold = candidate(dry_air_mass_kg=1e-8)
    with pytest.raises(SaturatedEntryScopeError, match="BULK_GAS_SUPERSATURATION"):
        candidate(dry_air_mass_kg=0.02 * scaffold.initial_liquid_mass_kg,
                  initial_primary_vapour_nh3_mass_kg=0.5 * scaffold.initial_liquid_mass_kg,
                  initial_primary_vapour_enthalpy_J=0.5 * scaffold.initial_liquid_mass_kg
                  * scaffold.nh3_low_pressure_caloric_enthalpy_J_kg(200.0))


def test_evolving_bulk_gas_supersaturation_guard_is_distinct_from_surface_mass_fraction_guard():
    model = candidate(dry_air_mass_kg=1e-8)
    with pytest.raises(SaturatedEntryScopeError, match="BULK_GAS_SUPERSATURATION"):
        model.transfer(0.2, 220.0, 200.0)


def test_large_transfer_coefficient_limit_approaches_declared_liquid_retaining_he_reference():
    baseline = candidate(dry_air_mass_kg=1e-8)
    equilibrium = baseline.homogeneous_equilibrium_liquid_state()
    rapid = candidate(dry_air_mass_kg=1e-8, mass_transfer_multiplier=100.0,
                      heat_transfer_multiplier=100.0)
    result = rapid.run(until_s=0.1, max_fraction_step=2e-3,
                       equilibrium_temperature_tolerance_K=1e-3)
    assert result["terminal_reason"] == "REACHED_DECLARED_NEAR_THERMAL_EQUILIBRIUM"
    assert abs(result["final"]["released_fraction"] - equilibrium["released_fraction"]) < 3e-7
    assert abs(result["final"]["liquid_temperature_K"] - equilibrium["common_temperature_K"]) < 2e-5


def test_he_reference_withholds_all_vapour_regime_pending_explicit_tail_closure():
    with pytest.raises(SaturatedEntryScopeError, match="FINITE_EXTINCTION"):
        candidate(dry_air_mass_kg=1e-6).homogeneous_equilibrium_liquid_state()


def test_explicit_finite_extinction_tail_conserves_mass_and_energy_without_liquid_clipping():
    values = dict(dry_air_mass_kg=1e-6, mass_transfer_multiplier=1000.0,
                  heat_transfer_multiplier=1000.0)
    coarse = candidate(**values).run(until_s=0.2, max_fraction_step=2e-3, tail_liquid_fraction=1e-6)
    fine = candidate(**values).run(until_s=0.2, max_fraction_step=2e-3, tail_liquid_fraction=1e-8)
    assert coarse["status"].startswith("COMPLETED_FINITE_LIQUID_EXTINCTION")
    assert coarse["final"]["liquid_mass_kg"] == 0.0
    assert coarse["final"]["vapour_nh3_mass_kg"] == candidate(**values).initial_liquid_mass_kg
    assert abs(coarse["total_enthalpy_residual_J"]) < 1e-10
    assert abs(coarse["tail"]["liquid_extinction_time_s"] - fine["tail"]["liquid_extinction_time_s"]) < 1e-8
    assert coarse["tail"]["he_phase_branch"]["phase_branch"] == "ALL_GAS_HE"


def test_he_phase_classifier_prevents_extinction_tail_when_liquid_equilibrium_exists():
    assert candidate(dry_air_mass_kg=1e-8).homogeneous_equilibrium_phase_branch()["phase_branch"] == "LIQUID_RETAINING_HE"
    assert candidate(dry_air_mass_kg=1e-6).homogeneous_equilibrium_phase_branch()["phase_branch"] == "ALL_GAS_HE"
