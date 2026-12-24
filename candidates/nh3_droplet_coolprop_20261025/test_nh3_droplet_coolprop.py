from __future__ import annotations
import pytest
from nh3_droplet_coolprop import AmbientDryAir, CoolPropNH3, CoolPropNH3DryAirDroplet, PhysicalScopeError

def air(**x):
    v=dict(temperature_K=300.,pressure_Pa=101325.)|x
    return AmbientDryAir(**v)

def test_saturation_is_self_consistent_and_above_freezing():
    p=CoolPropNH3.saturation(220.)
    assert p.pressure_Pa>0 and p.liquid_density_kg_m3>0 and p.latent_heat_J_kg>0
    assert p.liquid_enthalpy_J_kg < p.vapour_enthalpy_J_kg

def test_conservative_energy_and_dynamic_surface_psat():
    m=CoolPropNH3DryAirDroplet(air(),initial_temperature_K=220.,initial_diameter_m=1e-3)
    out=m.run(until_s=.02,dt_s=.001)
    assert abs(out['energy_residual_J'])<1e-9
    assert out['rows'][-1]['surface_pressure_Pa'] != pytest.approx(out['rows'][0]['surface_pressure_Pa'])

def test_triple_and_boiling_are_fail_closed_not_temperature_clamped():
    with pytest.raises(PhysicalScopeError,match='LIQUID_BOUND'):
        CoolPropNH3.saturation(CoolPropNH3.triple_temperature_K)
    with pytest.raises(PhysicalScopeError,match='SURFACE_BOILING'):
        CoolPropNH3DryAirDroplet(air(),initial_temperature_K=250.,initial_diameter_m=1e-3)

def test_wet_air_rejected():
    with pytest.raises(PhysicalScopeError,match='WET_AIR'):
        CoolPropNH3DryAirDroplet(air(relative_humidity=.01),initial_temperature_K=220.,initial_diameter_m=1e-3)

def test_isothermal_actual_property_d2_fixture_closes_energy():
    m=CoolPropNH3DryAirDroplet(air(),initial_temperature_K=220.,initial_diameter_m=1e-3,mode='isothermal_fixture')
    out=m.run(until_s=.02,dt_s=.001)
    assert out['final']['thermostat_work_J']>0
    assert abs(out['energy_residual_J'])<1e-9
