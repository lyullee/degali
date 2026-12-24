from __future__ import annotations

import pytest

from finite_carrier_dry_nh3_air import FiniteCarrierDryNH3Drop, FiniteCarrierScopeError


def candidate(**kwargs):
    values = dict(liquid_temperature_K=220.0, diameter_m=5e-4, dry_air_mass_kg=5e-6,
                  gas_temperature_K=300.0)
    values.update(kwargs)
    return FiniteCarrierDryNH3Drop(**values)


def test_explicit_carrier_ledger_and_dry_air_mass_are_conserved():
    model = candidate()
    result = model.run(until_s=0.01, maximum_dt_s=0.001)
    assert result["status"].startswith("COMPLETED")
    assert result["final"]["dry_air_mass_kg"] == result["initial"]["dry_air_mass_kg"]
    assert result["final"]["vapour_nh3_mass_kg"] > 0
    assert abs(result["total_enthalpy_residual_J"]) < 1e-9
    assert result["recipient_qualified"] is False


def test_zero_carrier_is_rejected_instead_of_inferred_from_heat():
    with pytest.raises(FiniteCarrierScopeError, match="explicit positive dry-air"):
        candidate(dry_air_mass_kg=0.0)


def test_initial_bulk_saturation_is_withheld_not_condensed_or_clipped():
    with pytest.raises(FiniteCarrierScopeError, match="BULK_SATURATION"):
        candidate(dry_air_mass_kg=1e-9, initial_vapour_nh3_mass_kg=1e-6)


def test_near_saturated_liquid_entry_is_withheld_without_temperature_nudge():
    with pytest.raises(FiniteCarrierScopeError, match="NEAR_SATURATION"):
        candidate(liquid_temperature_K=239.8343186197901)
