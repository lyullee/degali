"""Bounded ideal-gas NH3/dry-air property and energy-reference contract.

NASA7 coefficients are copied from Cantera 3.1's bundled nasa_gas.yaml
(TPIS89/TPIS78/L6/88 entries), whose low-temperature interval is 200--1000 K.
This is not an NH3-air mixture EOS, flash model, or source handoff.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
import hashlib, json, math
from typing import Mapping
import CoolProp.CoolProp as CP

RU=8.31446261815324; TMIN=200.; TMAX=500.; PMIN=50_000.; PMAX=1_000_000.
SPECIES=("NH3","N2","O2","Ar"); MW={"NH3":.01703052,"N2":.0280134,"O2":.0319988,"Ar":.039948}
# Cantera 3.1 nasa_gas.yaml: NASA7 low-T [200,1000] K coefficients.
A={"NH3":(4.30177808,-4.7712733e-3,2.19341619e-5,-2.29856489e-8,8.28992268e-12,-6748.06394,-.690644393),"N2":(3.53100528,-1.23660987e-4,-5.02999437e-7,2.43530612e-9,-1.40881235e-12,-1046.97628,2.96747468),"O2":(3.78245636,-2.99673415e-3,9.847302e-6,-9.68129508e-9,3.24372836e-12,-1063.94356,3.65767573),"Ar":(2.5,0.,0.,0.,0.,-745.375,4.37967491)}
AIR_X={"N2":.78084,"O2":.20946,"Ar":.00934}

class ContractError(ValueError): pass
@dataclass(frozen=True)
class Input:
    temperature_k:float; pressure_pa:float; nh3_mass_fraction:float; declared_source_phase:str="gas"; has_liquid:bool=False; has_aerosol:bool=False; has_water:bool=False; has_ice:bool=False
@dataclass(frozen=True)
class Output:
    temperature_k:float; pressure_pa:float; mass_fractions:dict[str,float]; mole_fractions:dict[str,float]; rho_kg_m3:float; R_j_kg_k:float; cp_j_kg_k:float; cv_j_kg_k:float; h_flow_j_kg:float; u_stored_j_kg:float; phase_screen:str; energy_reference:str; qualification:bool=False

def nasa_molar(species,T):
    if not 200.<=T<=1000.: raise ContractError("NASA7_TEMPERATURE_RANGE_REJECTED")
    a1,a2,a3,a4,a5,a6,_=A[species]; cp=RU*(a1+a2*T+a3*T*T+a4*T**3+a5*T**4); h=RU*T*(a1+a2*T/2+a3*T*T/3+a4*T**3/4+a5*T**4/5+a6/T); return cp,h
def _dry_air():
    denom=math.fsum(AIR_X[s]*MW[s] for s in AIR_X); return {s:AIR_X[s]*MW[s]/denom for s in AIR_X}
def _species_mass(y):
    if not math.isfinite(y) or not 0<=y<=1: raise ContractError("INVALID_NH3_MASS_FRACTION")
    out={"NH3":y}; out.update({s:(1-y)*v for s,v in _dry_air().items()}); return out
def _mole(mass):
    den=math.fsum(mass[s]/MW[s] for s in SPECIES); return {s:(mass[s]/MW[s])/den for s in SPECIES}
def _phase(T,p,x):
    if T<CP.PropsSI("Tcrit","Ammonia"):
        ps=CP.PropsSI("P","T",T,"Q",1,"Ammonia")
        if x["NH3"]*p>=ps: raise ContractError("PURE_NH3_SATURATION_SCREEN_REJECTED")
        return "p_NH3 < p_sat,pure_NH3; NH3-air_VLE_unmodelled"
    return "T>=Tcrit,NH3; mixture_VLE_unmodelled"
def properties(q:Input):
    if q.declared_source_phase!="gas": raise ContractError("DECLARED_SOURCE_PHASE_NOT_GAS")
    for flag,name in ((q.has_liquid,"LIQUID"),(q.has_aerosol,"AEROSOL"),(q.has_water,"WATER"),(q.has_ice,"ICE")):
        if flag: raise ContractError(name+"_SOURCE_UNSUPPORTED")
    if not all(math.isfinite(z) for z in (q.temperature_k,q.pressure_pa)) or not TMIN<=q.temperature_k<=TMAX or not PMIN<=q.pressure_pa<=PMAX: raise ContractError("T_OR_P_OUTSIDE_CONTRACT")
    mass=_species_mass(q.nh3_mass_fraction); mole=_mole(mass); screen=_phase(q.temperature_k,q.pressure_pa,mole)
    cp_i={s:nasa_molar(s,q.temperature_k)[0]/MW[s] for s in SPECIES}; h_i={s:nasa_molar(s,q.temperature_k)[1]/MW[s] for s in SPECIES}
    R=math.fsum(mass[s]*RU/MW[s] for s in SPECIES); cp=math.fsum(mass[s]*cp_i[s] for s in SPECIES); h=math.fsum(mass[s]*h_i[s] for s in SPECIES); cv=cp-R
    if cv<=0 or not all(math.isfinite(z) for z in (R,cp,h,cv)): raise ContractError("INVALID_CALORIC_STATE")
    rho=q.pressure_pa/(R*q.temperature_k); u=h-R*q.temperature_k
    return Output(q.temperature_k,q.pressure_pa,mass,mole,rho,R,cp,cv,h,u,screen,"NASA7 species common reference; u_stored=h_flow-R_mix*T; reference shifts apply to both consistently")
def fingerprint(): return hashlib.sha256(json.dumps({"T":[TMIN,TMAX],"P":[PMIN,PMAX],"A":A,"air_x":AIR_X,"model":"NASA7 ideal dry NH3-air"},sort_keys=True).encode()).hexdigest()
