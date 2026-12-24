"""Constant-density NH3/dry-air Fick transport contract for numerical tests.

This is deliberately not a compressible, buoyant, turbulent, or calibrated
NH3-air dispersion model.  Its default diffusivity is a benchmark value only.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np

RU=8.31446261815324; MW_NH3=.01703052; MW_AIR=.02896546
NASA_NH3=(4.30177808,-4.7712733e-3,2.19341619e-5,-2.29856489e-8,8.28992268e-12,-6748.06394)
NASA_AIR=(3.529,0.,0.,0.,0.,0.) # not used for a physical air EOS; see air_h reference below.

class TransportContractError(ValueError): pass
@dataclass(frozen=True)
class DiffusionContract:
    diffusivity_m2_s:float=2.0e-5
    model_id:str="constant_Fick_numerical_benchmark_only"
    evidence_id:str="NO_EMPIRICAL_NH3_AIR_DIFFUSIVITY_EVIDENCE"
    temperature_range_k:tuple[float,float]=(200.,500.)
    pressure_range_pa:tuple[float,float]=(50_000.,1_000_000.)
    physical_qualification:bool=False
    def __post_init__(self):
        if not math.isfinite(self.diffusivity_m2_s) or self.diffusivity_m2_s<=0 or not self.model_id or not self.evidence_id: raise TransportContractError("INVALID_DIFFUSION_CONTRACT")
@dataclass(frozen=True)
class GasState:
    temperature_k:float; pressure_pa:float; density_kg_m3:float; y_nh3:np.ndarray; boundary:str="periodic"; declared_source_phase:str="gas"; has_liquid:bool=False; has_aerosol:bool=False; has_water:bool=False; has_ice:bool=False

def _validate(q:GasState,c:DiffusionContract):
    if q.declared_source_phase!="gas": raise TransportContractError("DECLARED_SOURCE_PHASE_NOT_GAS")
    for flag,name in ((q.has_liquid,"LIQUID"),(q.has_aerosol,"AEROSOL"),(q.has_water,"WATER"),(q.has_ice,"ICE")):
        if flag: raise TransportContractError(name+"_SOURCE_UNSUPPORTED")
    if q.boundary not in ("periodic","zero_flux"): raise TransportContractError("UNSUPPORTED_BOUNDARY")
    if not all(math.isfinite(x) and x>0 for x in (q.temperature_k,q.pressure_pa,q.density_kg_m3)): raise TransportContractError("INVALID_THERMODYNAMIC_STATE")
    if not c.temperature_range_k[0]<=q.temperature_k<=c.temperature_range_k[1] or not c.pressure_range_pa[0]<=q.pressure_pa<=c.pressure_range_pa[1]: raise TransportContractError("T_OR_P_OUTSIDE_CONTRACT")
    y=np.asarray(q.y_nh3,float)
    if y.ndim!=1 or len(y)<3 or not np.all(np.isfinite(y)) or np.any(y<0) or np.any(y>1): raise TransportContractError("INVALID_COMPOSITION")
    return y

def _h_nh3(T):
    a1,a2,a3,a4,a5,a6=NASA_NH3; return RU*T*(a1+a2*T/2+a3*T*T/3+a4*T**3/4+a5*T**4/5+a6/T)/MW_NH3
def _h_air(T):
    # Same fixed dry-air reference used only for enthalpy-flux bookkeeping.
    # cp=1004.8 J/kg/K and h(0)=0; it is not presented as a real-air EOS.
    return 1004.8*T
def species_enthalpies(T): return {"NH3":_h_nh3(T),"air":_h_air(T)}

def face_fluxes(q:GasState,dx_m:float,c:DiffusionContract):
    y=_validate(q,c)
    if not math.isfinite(dx_m) or dx_m<=0: raise TransportContractError("INVALID_DX")
    if q.boundary=="periodic": right=np.roll(y,-1); grad=(right-y)/dx_m
    else:
        grad=np.empty(len(y)+1); grad[0]=0.;grad[-1]=0.;grad[1:-1]=(y[1:]-y[:-1])/dx_m
        j=-q.density_kg_m3*c.diffusivity_m2_s*grad; return {"J_NH3":j,"J_air":-j,"energy_flux":species_enthalpies(q.temperature_k)["NH3"]*j+species_enthalpies(q.temperature_k)["air"]*(-j)}
    j=-q.density_kg_m3*c.diffusivity_m2_s*grad
    return {"J_NH3":j,"J_air":-j,"energy_flux":species_enthalpies(q.temperature_k)["NH3"]*j+species_enthalpies(q.temperature_k)["air"]*(-j)}

def advance_diffusion(q:GasState,dx_m:float,dt_s:float,c:DiffusionContract):
    y=_validate(q,c)
    if not math.isfinite(dt_s) or dt_s<=0: raise TransportContractError("INVALID_DT")
    r=c.diffusivity_m2_s*dt_s/dx_m**2
    if r>.5: raise TransportContractError("DIFFUSION_STABILITY_LIMIT_EXCEEDED")
    f=face_fluxes(q,dx_m,c); j=f["J_NH3"]
    if q.boundary=="periodic": div=(j-np.roll(j,1))/dx_m
    else: div=(j[1:]-j[:-1])/dx_m
    new=y-dt_s/q.density_kg_m3*div
    if np.any(new<0) or np.any(new>1): raise TransportContractError("COMPOSITION_POSITIVITY_LOST")
    qnew=GasState(q.temperature_k,q.pressure_pa,q.density_kg_m3,new,q.boundary,q.declared_source_phase,q.has_liquid,q.has_aerosol,q.has_water,q.has_ice)
    e=f["energy_flux"]
    energy_change=-dt_s/dx_m*((e-np.roll(e,1)) if q.boundary=="periodic" else (e[1:]-e[:-1]))
    return {"state":qnew,"J_NH3":f["J_NH3"],"J_air":f["J_air"],"energy_flux":e,"cell_energy_change_j_m3":energy_change,"r":r,"qualification":False,"compressible_advection_qualification":False}

def advance_constant_density_advection_diffusion(q:GasState,dx_m:float,dt_s:float,velocity_m_s:float,c:DiffusionContract):
    """Optional conservative scalar advection; explicitly not a compressible-flow solver."""
    y=_validate(q,c)
    if q.boundary!="periodic": raise TransportContractError("ADVECTION_REQUIRES_PERIODIC_BOUNDARY")
    if not math.isfinite(velocity_m_s) or abs(velocity_m_s)*dt_s/dx_m>1: raise TransportContractError("ADVECTION_CFL_EXCEEDED")
    diff=advance_diffusion(q,dx_m,dt_s,c); yd=diff["state"].y_nh3; donor=yd if velocity_m_s>=0 else np.roll(yd,-1); flux=velocity_m_s*donor; new=yd-dt_s/dx_m*(flux-np.roll(flux,1))
    if np.any(new<0) or np.any(new>1): raise TransportContractError("COMPOSITION_POSITIVITY_LOST")
    diff["state"]=GasState(q.temperature_k,q.pressure_pa,q.density_kg_m3,new,q.boundary,q.declared_source_phase,q.has_liquid,q.has_aerosol,q.has_water,q.has_ice);diff["constant_density_advection_cfl"]=abs(velocity_m_s)*dt_s/dx_m;return diff
