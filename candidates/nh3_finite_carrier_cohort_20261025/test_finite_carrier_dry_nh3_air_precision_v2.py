from finite_carrier_dry_nh3_air_precision_v2 import FiniteCarrierDryNH3DropPrecisionV2


def test_precision_control_uses_finite_energy_relative_ledger_without_correction():
    model = FiniteCarrierDryNH3DropPrecisionV2(liquid_temperature_K=239.5, diameter_m=2e-4,
                                                dry_air_mass_kg=1e-7, gas_temperature_K=300.)
    out = model.run(until_s=.01, maximum_dt_s=2.5e-4)
    assert out["status"].startswith("COMPLETED")
    assert abs(out["total_enthalpy_residual_J"]) <= model.ledger_energy_relative_tolerance*abs(model.initial_total_enthalpy_J)
