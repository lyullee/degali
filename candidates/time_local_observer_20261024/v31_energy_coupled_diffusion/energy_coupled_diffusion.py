"""Constant-density conservative NH3/dry-air diffusion energy substep.

No momentum, gravity, thermal conduction, turbulence, real-mixture EOS, or
source handoff is present. Pressure is a diagnostic from ideal-gas state only.
"""
from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np
RU=8.31446261815324; TLO=200.;THI=500.; PMIN=50_000.;PMAX=1_000_000.
MW={"NH3":.01703052,"N2":.0280134,"O2":.0319988,"Ar":.039948}
A={"NH3":(4.30177808,-4.7712733e-3,2.19341619e-5,-2.29856489e-8,8.28992268e-12,-6748.06394),"N2":(3.53100528,-1.23660987e-4,-5.02999437e-7,2.43530612e-9,-1.40881235e-12,-1046.97628),"O2":(3.78245636,-2.99673415e-3,9.847302e-6,-9.68129508e-9,3.24372836e-12,-1063.94356),"Ar":(2.5,0.,0.,0.,0.,-745.375)}
AIR_X={"N2":.78084,"O2":.20946,"Ar":.00934}
class ContractError(ValueError):pass
@dataclass(frozen=True)
class Contract:
    D_m2_s:float=2e-5; evidence_id:str="NO_EMPIRICAL_NH3_AIR_DIFFUSIVITY_EVIDENCE"; h_shift_nh3_j_kg:float=0.; h_shift_air_j_kg:float=0.; physical_qualification:bool=False
    def __post_init__(self):
        if not math.isfinite(self.D_m2_s) or self.D_m2_s<=0 or not self.evidence_id: raise ContractError("INVALID_DIFFUSION_CONTRACT")
@dataclass(frozen=True)
class State:
    temperature_k:np.ndarray; y_nh3:np.ndarray; rho_kg_m3:float; pressure_reference_pa:float; boundary:str="periodic"; declared_source_phase:str="gas"; has_liquid:bool=False;has_aerosol:bool=False;has_water:bool=False;has_ice:bool=False; rhoE_j_m3:np.ndarray|None=None

def _air_mass():
    den=sum(AIR_X[s]*MW[s] for s in AIR_X);return {s:AIR_X[s]*MW[s]/den for s in AIR_X}
def _nasa(s,T):
    a1,a2,a3,a4,a5,a6=A[s];cp=RU*(a1+a2*T+a3*T*T+a4*T**3+a5*T**4);h=RU*T*(a1+a2*T/2+a3*T*T/3+a4*T**3/4+a5*T**4/5+a6/T);return cp/MW[s],h/MW[s]
def thermo(T,y,c):
    if not TLO<=T<=THI or not 0<=y<=1: raise ContractError("THERMO_STATE_OUTSIDE_CONTRACT")
    cpN,hN=_nasa("NH3",T);uN=hN-RU/MW["NH3"]*T+c.h_shift_nh3_j_kg;hN+=c.h_shift_nh3_j_kg
    cpA=hA=RA=0.
    for s,w in _air_mass().items():
        cp,h=_nasa(s,T);cpA+=w*cp;hA+=w*h;RA+=w*RU/MW[s]
    uA=hA-RA*T+c.h_shift_air_j_kg;hA+=c.h_shift_air_j_kg
    R=y*RU/MW["NH3"]+(1-y)*RA;cp=y*cpN+(1-y)*cpA;h=y*hN+(1-y)*hA;u=y*uN+(1-y)*uA
    return {"R":R,"cp":cp,"cv":cp-R,"h":h,"u":u,"hN":hN,"hA":hA}
def _validate(q,c):
    if q.declared_source_phase!="gas":raise ContractError("DECLARED_SOURCE_PHASE_NOT_GAS")
    for f,n in ((q.has_liquid,"LIQUID"),(q.has_aerosol,"AEROSOL"),(q.has_water,"WATER"),(q.has_ice,"ICE")):
        if f:raise ContractError(n+"_SOURCE_UNSUPPORTED")
    T=np.asarray(q.temperature_k,float);y=np.asarray(q.y_nh3,float)
    if T.ndim!=1 or y.shape!=T.shape or len(T)<3 or not np.all(np.isfinite(T)) or not np.all(np.isfinite(y)) or np.any(T<TLO) or np.any(T>THI) or np.any(y<0) or np.any(y>1):raise ContractError("INVALID_STATE")
    if not math.isfinite(q.rho_kg_m3) or q.rho_kg_m3<=0 or not PMIN<=q.pressure_reference_pa<=PMAX or q.boundary!="periodic":raise ContractError("UNSUPPORTED_STATE_OR_BOUNDARY")
    return T,y
def initialise(q,c):
    T,y=_validate(q,c);e=np.array([thermo(t,z,c)["u"] for t,z in zip(T,y)])*q.rho_kg_m3;return State(T.copy(),y.copy(),q.rho_kg_m3,q.pressure_reference_pa,q.boundary,q.declared_source_phase,q.has_liquid,q.has_aerosol,q.has_water,q.has_ice,e)
def _invert_u(target,y,c):
    lo,hi=TLO,THI;ulo=thermo(lo,y,c)["u"];uhi=thermo(hi,y,c)["u"]
    if target<ulo or target>uhi:raise ContractError("TEMPERATURE_ROOT_OUT_OF_RANGE")
    for _ in range(70):
        mid=(lo+hi)/2
        if thermo(mid,y,c)["u"]<target:lo=mid
        else:hi=mid
    return (lo+hi)/2
def advance(q,dx,dt,c):
    T,y=_validate(q,c)
    if q.rhoE_j_m3 is None: q=initialise(q,c)
    if not math.isfinite(dx) or not math.isfinite(dt) or min(dx,dt)<=0:raise ContractError("INVALID_STEP")
    r=c.D_m2_s*dt/dx**2
    if r>.5:raise ContractError("DIFFUSION_STABILITY_LIMIT_EXCEEDED")
    grad=(np.roll(y,-1)-y)/dx;JN=-q.rho_kg_m3*c.D_m2_s*grad;JA=-JN
    Tf=.5*(T+np.roll(T,-1));hN=np.array([thermo(t,.5,c)["hN"] for t in Tf]);hA=np.array([thermo(t,.5,c)["hA"] for t in Tf]);qH=hN*JN+hA*JA
    divJ=(JN-np.roll(JN,1))/dx;divH=(qH-np.roll(qH,1))/dx;yn=y-dt/q.rho_kg_m3*divJ;rhoEn=q.rhoE_j_m3-dt*divH
    if np.any(yn<0) or np.any(yn>1):raise ContractError("COMPOSITION_POSITIVITY_LOST")
    Tn=np.array([_invert_u(e/q.rho_kg_m3,z,c) for e,z in zip(rhoEn,yn)])
    recon=np.array([q.rho_kg_m3*thermo(t,z,c)["u"] for t,z in zip(Tn,yn)]);err=float(np.max(abs(recon-rhoEn)))
    if err>1e-6:raise ContractError("STORED_ENERGY_TEMPERATURE_INCONSISTENT")
    pn=np.array([q.rho_kg_m3*thermo(t,z,c)["R"]*t for t,z in zip(Tn,yn)])
    return {"state":State(Tn,yn,q.rho_kg_m3,q.pressure_reference_pa,q.boundary,q.declared_source_phase,q.has_liquid,q.has_aerosol,q.has_water,q.has_ice,rhoEn),"J_NH3":JN,"J_air":JA,"enthalpy_flux":qH,"r":r,"temperature_reconstruction_error_j_m3":err,"pressure_diagnostic_pa":pn,"compressible_flow_qualification":False,"gravity_buoyancy_qualification":False}
