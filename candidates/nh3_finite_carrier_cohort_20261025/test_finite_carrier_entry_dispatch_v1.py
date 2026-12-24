from CoolProp.CoolProp import PropsSI

from finite_carrier_entry_dispatch_v1 import FiniteCarrierEntry, dispatch_finite_carrier_entry


def _subcooled(**updates):
    pressure, temperature = 101325.0, 239.2
    data = dict(pressure_Pa=pressure, liquid_temperature_K=temperature,
                liquid_specific_enthalpy_J_kg=float(PropsSI("Hmass", "T", temperature, "P", pressure, "Ammonia")),
                diameter_m=2e-4, dry_air_mass_kg=1e-8, carrier_gas_temperature_K=300.0)
    data.update(updates)
    return FiniteCarrierEntry(**data)


def test_subcooled_zero_primary_entry_is_not_promoted_to_saturated():
    out = dispatch_finite_carrier_entry(_subcooled())
    assert out["route"] == "subcooled_dry_nh3_air"
    assert out["source_subcooling_pressure_Pa"] > 100.0


def test_subcooled_source_enthalpy_mismatch_is_withheld_not_heated():
    entry = _subcooled(liquid_specific_enthalpy_J_kg=194405.44418485774)
    out = dispatch_finite_carrier_entry(entry)
    assert out["status"] == "WITHHELD_SUBCOOLED_SOURCE_ENTHALPY_REFERENCE_MISMATCH"


def test_subcooled_primary_energy_is_retained_as_unmapped_not_zeroed():
    out = dispatch_finite_carrier_entry(_subcooled(primary_vapour_nh3_mass_kg=1e-10, primary_vapour_enthalpy_J=1e-4))
    assert out["status"] == "WITHHELD_SUBCOOLED_PRIMARY_VAPOUR_ENERGY_REFERENCE_UNMAPPED"


def test_exact_saturated_entry_uses_saturated_route():
    pressure = 101325.0
    temperature = float(PropsSI("T", "P", pressure, "Q", 0, "Ammonia"))
    enthalpy = float(PropsSI("Hmass", "P", pressure, "Q", 0, "Ammonia"))
    out = dispatch_finite_carrier_entry(FiniteCarrierEntry(pressure, temperature, enthalpy, 2e-4, 1e-8, 300.0))
    assert out["route"] == "exact_saturated_entry"
