"""Fail-closed ledger bridge: conservative flash -> actual-property droplet.

It accepts the existing `conservative_flash_partition` bin schema but does not
calculate flash quality, capture, breakup, carrier mixing, or PSS state.  The
bridge rejects an inconsistent liquid-enthalpy handoff instead of silently
resetting it to the droplet's saturated-liquid enthalpy.
"""
from __future__ import annotations
import math
from nh3_droplet_coolprop import CoolPropNH3DryAirDroplet, PhysicalScopeError

class FlashBridgeError(ValueError): pass

def bridge(flash_bin: dict, droplet: CoolPropNH3DryAirDroplet, *, tolerance_J: float=1e-8) -> dict:
    keys=('vapour_kg','entrained_liquid_kg','captured_liquid_kg','vapour_enthalpy_J','entrained_liquid_enthalpy_J','captured_liquid_enthalpy_J','static_enthalpy_J','kinetic_J','mass_residual_kg','energy_residual_J')
    if any(k not in flash_bin for k in keys): raise FlashBridgeError('flash bin lacks conserved partition fields')
    f={k:float(flash_bin[k]) for k in keys}
    if not all(math.isfinite(x) for x in f.values()) or min(f['vapour_kg'],f['entrained_liquid_kg'],f['captured_liquid_kg'])<0:
        raise FlashBridgeError('invalid flash ledger')
    if abs(f['mass_residual_kg'])>tolerance_J or abs(f['energy_residual_J'])>tolerance_J:
        raise FlashBridgeError('upstream flash ledger is not closed')
    p=droplet.props(); expected=f['entrained_liquid_kg']*p.liquid_enthalpy_J_kg
    if abs(expected-f['entrained_liquid_enthalpy_J'])>tolerance_J*max(1.,abs(expected)):
        raise FlashBridgeError('WITHHELD_FLASH_TO_DROPLET_LIQUID_ENTHALPY_REFERENCE_MISMATCH')
    if abs(f['entrained_liquid_kg']-droplet.initial.liquid_mass_kg)>tolerance_J*max(1.,f['entrained_liquid_kg']):
        raise FlashBridgeError('WITHHELD_FLASH_TO_DROPLET_LIQUID_MASS_MISMATCH')
    return {'status':'FLASH_TO_DROPLET_LEDGER_ACCEPTED_NOT_SPRAY_VALIDATED','flash_vapour_kg':f['vapour_kg'],
            'captured_liquid_kg_excluded':f['captured_liquid_kg'],'initial_airborne_liquid_kg':f['entrained_liquid_kg'],
            'flash_static_enthalpy_J':f['static_enthalpy_J'],'flash_kinetic_J':f['kinetic_J'],
            'enthalpy_reference':'CoolProp default NH3 reference; no runtime reference-state mutation',
            'liquid_NH3_to_water':False}

def close_after_droplet(flash_bin:dict,droplet:CoolPropNH3DryAirDroplet,accepted:dict,*,tolerance_J:float=1e-8)->dict:
    f={k:float(flash_bin[k]) for k in ('vapour_kg','captured_liquid_kg','vapour_enthalpy_J','captured_liquid_enthalpy_J','static_enthalpy_J')}
    s=droplet.state;p=droplet.props()
    final_energy=f['vapour_enthalpy_J']+f['captured_liquid_enthalpy_J']+s.vapour_energy_J+s.liquid_mass_kg*p.liquid_enthalpy_J_kg
    initial=f['static_enthalpy_J']+s.ambient_heat_J+s.thermostat_work_J
    residual=initial-final_energy
    if abs(residual)>tolerance_J*max(1.,abs(initial)): raise FlashBridgeError('flash-droplet combined energy ledger failed')
    remaining=s.liquid_mass_kg
    return {'status':'WITHHELD_AIRBORNE_LIQUID_REMAINS' if remaining>0 else 'GAS_LEDGER_AVAILABLE_NOT_PSS_VALIDATED',
            'flash_vapour_kg':f['vapour_kg'],'droplet_evaporated_NH3_kg':s.vapour_mass_kg,
            'airborne_liquid_NH3_kg':remaining,'captured_liquid_NH3_kg_excluded':f['captured_liquid_kg'],
            'airborne_gas_NH3_kg':f['vapour_kg']+s.vapour_mass_kg,
            'combined_energy_residual_J':residual,'gas_to_PSS_automatic':False,
            'required_next':'carrier air/water composition, mixture EOS/reference conversion, and PSS state applicability'}
