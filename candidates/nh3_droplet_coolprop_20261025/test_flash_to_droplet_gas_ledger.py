from nh3_droplet_coolprop import AmbientDryAir,CoolPropNH3DryAirDroplet
from flash_to_droplet_gas_ledger import bridge,close_after_droplet,FlashBridgeError
import pytest
def row(m,h):
 return {'vapour_kg':0.,'entrained_liquid_kg':m,'captured_liquid_kg':0.,'vapour_enthalpy_J':0.,'entrained_liquid_enthalpy_J':m*h,'captured_liquid_enthalpy_J':0.,'static_enthalpy_J':m*h,'kinetic_J':0.,'mass_residual_kg':0.,'energy_residual_J':0.}
def make(): return CoolPropNH3DryAirDroplet(AmbientDryAir(temperature_K=300,pressure_Pa=101325),initial_temperature_K=220,initial_diameter_m=1e-3)
def test_combined_flash_droplet_ledger_closes_and_withholds_remaining_liquid():
 d=make();p=d.props();f=row(d.initial.liquid_mass_kg,p.liquid_enthalpy_J_kg);a=bridge(f,d);d.run(until_s=.01,dt_s=.001);o=close_after_droplet(f,d,a);assert o['status']=='WITHHELD_AIRBORNE_LIQUID_REMAINS';assert abs(o['combined_energy_residual_J'])<1e-8
def test_reference_mismatch_is_not_silently_corrected():
 d=make();p=d.props();f=row(d.initial.liquid_mass_kg,p.liquid_enthalpy_J_kg+1); 
 with pytest.raises(FlashBridgeError,match='ENTHALPY_REFERENCE'):bridge(f,d)
