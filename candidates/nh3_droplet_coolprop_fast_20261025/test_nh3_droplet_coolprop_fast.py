from __future__ import annotations

from pathlib import Path
import sys
import math

import pytest

HERE = Path(__file__).resolve().parent
V1 = HERE.parent / "nh3_droplet_coolprop_20261025"
for path in (HERE, V1):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from nh3_droplet_coolprop import AmbientDryAir, CoolPropNH3, CoolPropNH3DryAirDroplet, PhysicalScopeError
from nh3_droplet_coolprop_fast import AbstractStateNH3Saturation, FastCoolPropNH3DryAirDroplet


def air(**kwargs):
    return AmbientDryAir(temperature_K=300.0, pressure_Pa=101325.0, **kwargs)


def test_saturation_backend_matches_v1_property_grid_without_reference_mutation():
    backend = AbstractStateNH3Saturation()
    for temperature in (200.0, 210.0, 220.0, 230.0):
        expected, got = CoolPropNH3.saturation(temperature), backend.saturation(temperature)
        for name in ("pressure_Pa", "liquid_density_kg_m3", "liquid_enthalpy_J_kg", "vapour_enthalpy_J_kg", "liquid_cp_J_kg_K"):
            assert getattr(got, name) == pytest.approx(getattr(expected, name), rel=2e-12, abs=2e-8)
    assert FastCoolPropNH3DryAirDroplet.backend_audit.reference_state_mutated is False


def test_fast_trajectory_matches_v1_and_keeps_energy_tolerance():
    old = CoolPropNH3DryAirDroplet(air(), initial_temperature_K=220.0, initial_diameter_m=1e-3)
    fast = FastCoolPropNH3DryAirDroplet(air(), initial_temperature_K=220.0, initial_diameter_m=1e-3)
    old_result, fast_result = old.run(until_s=0.18, dt_s=0.001), fast.run(until_s=0.18, dt_s=0.001)
    for name in ("liquid_mass_kg", "temperature_K", "vapour_mass_kg", "vapour_energy_J", "ambient_heat_J", "time_s"):
        assert fast_result["final"][name] == pytest.approx(old_result["final"][name], rel=5e-11, abs=5e-13)
    assert abs(old_result["energy_residual_J"]) < 1e-9
    assert abs(fast_result["energy_residual_J"]) < 1e-9


def test_fast_backend_preserves_v1_dry_air_and_phase_gates():
    with pytest.raises(PhysicalScopeError, match="WET_AIR"):
        FastCoolPropNH3DryAirDroplet(air(relative_humidity=0.01), initial_temperature_K=220.0, initial_diameter_m=1e-3)
    with pytest.raises(PhysicalScopeError, match="LIQUID_BOUND"):
        AbstractStateNH3Saturation().saturation(CoolPropNH3.triple_temperature_K)
    with pytest.raises(PhysicalScopeError, match="SURFACE_BOILING"):
        FastCoolPropNH3DryAirDroplet(air(), initial_temperature_K=250.0, initial_diameter_m=1e-3)


def test_v1_stefan_mass_logarithm_is_retained_without_claiming_wet_air_closure():
    droplet = FastCoolPropNH3DryAirDroplet(air(), initial_temperature_K=220.0, initial_diameter_m=1e-3)
    transfer = droplet.transfer()
    ys = transfer["surface_mass_fraction"]
    assert math.log1p(transfer["spalding_mass"]) == pytest.approx(-math.log(1.0 - ys))
    # RH>0 remains fail-closed: the binary dry-air mass correction is not a
    # surrogate for NH3-water absorption, fog, or a multicomponent film.
    with pytest.raises(PhysicalScopeError, match="WET_AIR"):
        FastCoolPropNH3DryAirDroplet(air(relative_humidity=0.01), initial_temperature_K=220.0, initial_diameter_m=1e-3)
