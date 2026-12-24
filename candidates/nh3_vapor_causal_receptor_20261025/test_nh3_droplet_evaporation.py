from __future__ import annotations

import math

import pytest

from nh3_droplet_evaporation import (
    DryAirAmbient,
    DropletScopeError,
    flash_entrained_bin,
    LiquidNH3,
    NH3DryAirDroplet,
    legacy_gas_handoff,
    run_independent_bins,
)


def ambient(*, temperature_K=300.0) -> DryAirAmbient:
    return DryAirAmbient(
        temperature_K=temperature_K, pressure_Pa=1.0e6, density_kg_m3=10.0,
        thermal_conductivity_W_m_K=0.03, nh3_diffusivity_m2_s=1.0e-5,
        dynamic_viscosity_Pa_s=1.8e-5, cp_J_kg_K=1000.0,
    )


def liquid(*, temperature_K=220.0, minimum_temperature_K=180.0, **changes) -> LiquidNH3:
    values = dict(
        density_kg_m3=600.0, cp_J_kg_K=4700.0, latent_heat_J_kg=1.37e6,
        temperature_K=temperature_K, reference_temperature_K=200.0,
        surface_vapour_pressure_Pa=2.0e5, minimum_temperature_K=minimum_temperature_K,
    )
    values.update(changes)
    return LiquidNH3(**values)


def test_no_evaporation_limit_preserves_mass_and_energy():
    model = NH3DryAirDroplet(liquid(), ambient(), initial_diameter_m=1.0e-3, thermal_mode="no_evaporation")
    initial = model.state.liquid_mass_kg
    result = model.run(until_s=1.0, dt_s=0.1)
    assert result["state"]["liquid_mass_kg"] == pytest.approx(initial, rel=0, abs=1e-18)
    assert result["state"]["vapour_mass_kg"] == 0.0
    assert abs(result["energy_residual_J"]) < 1e-14


def test_latent_heat_limited_limit_uses_available_convective_heat():
    # The high transfer multiplier makes diffusion non-limiting.  With Tmin=T0,
    # the only permitted latent heat is the supplied gas-side heat.
    model = NH3DryAirDroplet(
        liquid(temperature_K=220.0, minimum_temperature_K=220.0), ambient(temperature_K=300.0),
        initial_diameter_m=1.0e-3, mass_transfer_multiplier=1.0e8,
    )
    coef = model.coefficients()
    step = model.step(1.0e-3)
    assert step.mass_rate_kg_s == pytest.approx(coef["convective_heat_rate_W"] / model.liquid.latent_heat_J_kg, rel=1e-12)
    assert step.state.temperature_K == pytest.approx(220.0, abs=1e-12)
    assert abs(step.energy_residual_J) < 1e-13


def test_isothermal_d_squared_limit_is_nearly_linear_under_refinement():
    model = NH3DryAirDroplet(liquid(), ambient(), initial_diameter_m=1.0e-3, thermal_mode="isothermal_prescribed")
    result = model.run(until_s=0.5, dt_s=0.005)
    rows = result["steps"]
    d2 = [row["diameter_m"] ** 2 for row in rows]
    slopes = [(d2[i + 1] - d2[i]) / 0.005 for i in range(len(d2) - 1)]
    mean = sum(slopes) / len(slopes)
    assert max(abs(value - mean) for value in slopes) / abs(mean) < 0.01
    assert result["state"]["thermostat_work_J"] > 0.0
    assert abs(result["energy_residual_J"]) < 1e-12


def test_independent_bins_close_mass_and_energy_without_rainout_prediction():
    result = run_independent_bins([(5e-4, 3), (1e-3, 2)], liquid=liquid(), ambient=ambient(),
                                  until_s=0.1, dt_s=0.005)
    assert abs(result["NH3_mass_residual_kg"]) < 1e-16
    assert abs(result["energy_residual_J"]) < 1e-12
    assert result["scope"].startswith("explicit supplied bins")


def test_flash_entrained_adapter_retains_captured_liquid_outside_airborne_path():
    row = flash_entrained_bin(
        flash_bin={"entrained_liquid_kg": 1.2e-6, "entrained_liquid_enthalpy_J": -0.8,
                   "captured_liquid_kg": 0.7e-6}, diameter_m=5e-4, liquid=liquid(),
    )
    assert row["multiplicity"] > 0
    assert row["captured_liquid_kg_excluded_from_airborne_evaporation"] == pytest.approx(0.7e-6)


def test_wet_air_and_surface_boiling_are_rejected_not_filled_with_water():
    wet = ambient().__class__(**(vars(ambient()) | {"relative_humidity": 0.1}))
    with pytest.raises(DropletScopeError, match="WET_AIR"):
        NH3DryAirDroplet(liquid(), wet, initial_diameter_m=1e-3)
    with pytest.raises(DropletScopeError, match="SURFACE_BOILING"):
        NH3DryAirDroplet(liquid(surface_vapour_pressure_Pa=1.0e6), ambient(), initial_diameter_m=1e-3)


def test_explicit_legacy_handoff_requires_carrier_energy_and_preserves_liquid_identity():
    handoff = legacy_gas_handoff(vapour_nh3_kg=2.0, vapour_enthalpy_J=300.0,
                                 carrier_mass_kg=3.0, carrier_enthalpy_J=200.0,
                                 vapour_reference_offset_to_legacy_J_kg=7.0,
                                 legacy_vapour_sensible_enthalpy_J_kg=-100.0,
                                 eos_vapour_sensible_enthalpy_J_kg=-108.0)
    assert handoff["mixture_mass_kg"] == 5.0
    assert handoff["legacy_mixture_enthalpy_J_kg"] == pytest.approx(102.8)
    assert handoff["reference_offset_to_legacy_J_kg"] == 7.0
    assert handoff["caloric_model_discrepancy_J_kg"] == 8.0
    assert handoff["liquid_NH3_transformed_to_water"] is False
