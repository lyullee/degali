"""v4 subcooled-liquid NH3 interface candidate.

Liquid properties are evaluated at the mechanically imposed droplet pressure
Pambient (Laplace pressure neglected explicitly), while interfacial vapour
uses saturated NH3 at droplet temperature. Near-saturation inputs are withheld
rather than temperature-nudged into the film model.
"""
from __future__ import annotations
import math
from CoolProp.CoolProp import PropsSI
NH3='Ammonia'
class SubcooledScopeError(ValueError):pass
class SubcooledNH3:
 triple=float(PropsSI('Ttriple',NH3));critical=float(PropsSI('Tcrit',NH3));ptriple=float(PropsSI('ptriple',NH3))
 @classmethod
 def state(cls,T,P,*,minimum_subcooling_pressure_Pa):
  if not cls.triple<T<cls.critical:raise SubcooledScopeError('WITHHELD_LIQUID_TEMPERATURE_BOUND')
  if not P>cls.ptriple+minimum_subcooling_pressure_Pa:raise SubcooledScopeError('WITHHELD_AMBIENT_PRESSURE_LIQUID_BOUND')
  ps=float(PropsSI('P','T',T,'Q',0,NH3))
  if P-ps<=minimum_subcooling_pressure_Pa:raise SubcooledScopeError('WITHHELD_NEAR_SATURATION_REQUIRES_COUPLED_FLASH_COOLING')
  try:
   return {'temperature_K':T,'ambient_pressure_Pa':P,'surface_saturation_pressure_Pa':ps,
    'liquid_enthalpy_J_kg':float(PropsSI('Hmass','T',T,'P',P,NH3)),
    'liquid_density_kg_m3':float(PropsSI('Dmass','T',T,'P',P,NH3)),
    'liquid_cp_J_kg_K':float(PropsSI('Cpmass','T',T,'P',P,NH3)),
    'vapour_enthalpy_J_kg':float(PropsSI('Hmass','T',T,'Q',1,NH3)),
    'reference':'CoolProp default NH3 reference; liquid=(T,Pambient), vapour=(T,Psat); Laplace pressure neglected'}
  except Exception as e:raise SubcooledScopeError(f'WITHHELD_COOLPROP_SUBCOOLED_STATE: {e}') from e
def validate_flash_entrained_row(row,*,temperature_K,ambient_pressure_Pa,minimum_subcooling_pressure_Pa=100.):
 """Accept only an explicit flash liquid ledger in the same T,P reference."""
 s=SubcooledNH3.state(temperature_K,ambient_pressure_Pa,minimum_subcooling_pressure_Pa=minimum_subcooling_pressure_Pa)
 m=float(row['entrained_liquid_kg']);h=float(row['entrained_liquid_enthalpy_J']);expected=m*s['liquid_enthalpy_J_kg']
 if abs(h-expected)>1e-8*max(1.,abs(expected)):raise SubcooledScopeError('WITHHELD_FLASH_LIQUID_ENTHALPY_TP_REFERENCE_MISMATCH')
 return {'status':'SUBCOOLED_FLASH_LIQUID_LEDGER_ACCEPTED_NOT_DROPLET_VALIDATED','liquid_state':s,'entrained_liquid_kg':m,'entrained_liquid_enthalpy_J':h,'energy_residual_J':h-expected,'saturated_entry_supported':False,'required_for_saturated_entry':'simultaneous implicit flash-cooling/evaporation model with primary validation'}
