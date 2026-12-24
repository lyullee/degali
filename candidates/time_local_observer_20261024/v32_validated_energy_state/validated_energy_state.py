"""Validated wrapper for v31's bounded energy-coupled diffusion substep.

It deliberately adds state-contract validation; it does not add flow, gravity,
VLE, a real NH3-air EOS, or a physical diffusion coefficient.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
import hashlib,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"v31_energy_coupled_diffusion"))
import energy_coupled_diffusion as core
import CoolProp.CoolProp as CP
class StateContractError(ValueError):pass
@dataclass(frozen=True)
class Contract:
    D_m2_s:float=2e-5; evidence_id:str="NO_EMPIRICAL_NH3_AIR_DIFFUSIVITY_EVIDENCE"; h_shift_nh3_j_kg:float=0.;h_shift_air_j_kg:float=0.;pdiag_min_pa:float=50_000.;pdiag_max_pa:float=1_000_000.
    def core(self):return core.Contract(self.D_m2_s,self.evidence_id,self.h_shift_nh3_j_kg,self.h_shift_air_j_kg)
    @property
    def fingerprint(self):return hashlib.sha256(json.dumps(asdict(self),sort_keys=True,allow_nan=False).encode()).hexdigest()
@dataclass(frozen=True)
class State:
    temperature_k:np.ndarray;y_nh3:np.ndarray;rho_kg_m3:float;pressure_reference_pa:float;rhoE_j_m3:np.ndarray|None=None;contract_fingerprint:str|None=None;boundary:str="periodic";declared_source_phase:str="gas";has_liquid:bool=False;has_aerosol:bool=False;has_water:bool=False;has_ice:bool=False
def _arrays(q):
    T=np.asarray(q.temperature_k,float);y=np.asarray(q.y_nh3,float)
    if T.ndim!=1 or y.shape!=T.shape or len(T)<3:raise StateContractError("TEMPERATURE_COMPOSITION_SHAPE_MISMATCH")
    if not np.all(np.isfinite(T)) or not np.all(np.isfinite(y)):raise StateContractError("NONFINITE_TEMPERATURE_OR_COMPOSITION")
    return T,y
def _core_state(q,energy=None):
    return core.State(np.asarray(q.temperature_k,float),np.asarray(q.y_nh3,float),q.rho_kg_m3,q.pressure_reference_pa,q.boundary,q.declared_source_phase,q.has_liquid,q.has_aerosol,q.has_water,q.has_ice,energy)
def _pdiag(T,y,rho,c):
    p=[]
    for t,z in zip(T,y):
        pval=rho*core.thermo(float(t),float(z),c.core())["R"]*float(t)
        if not math.isfinite(pval) or not c.pdiag_min_pa<=pval<=c.pdiag_max_pa:raise StateContractError("DIAGNOSTIC_PRESSURE_OUTSIDE_CONTRACT")
        air_inverse_molar_mass=sum(core._air_mass()[s]/core.MW[s] for s in core._air_mass())
        x=(z/core.MW["NH3"])/(z/core.MW["NH3"]+(1-z)*air_inverse_molar_mass)
        if t<CP.PropsSI("Tcrit","Ammonia") and x*pval>=CP.PropsSI("P","T",float(t),"Q",1,"Ammonia"):raise StateContractError("PURE_NH3_SATURATION_DIAGNOSTIC_REJECTED")
        p.append(pval)
    return np.asarray(p)
def initialise(q,c):
    T,y=_arrays(q);cs=_core_state(q)
    try:core._validate(cs,c.core())
    except Exception as e:raise StateContractError(str(e)) from e
    _pdiag(T,y,q.rho_kg_m3,c)
    if q.rhoE_j_m3 is None:
        out=core.initialise(cs,c.core()).rhoE_j_m3
    else:
        E=np.asarray(q.rhoE_j_m3,float)
        if E.shape!=T.shape:raise StateContractError("SUPPLIED_ENERGY_SHAPE_MISMATCH")
        if not np.all(np.isfinite(E)):raise StateContractError("SUPPLIED_ENERGY_NONFINITE")
        if q.contract_fingerprint!=c.fingerprint:raise StateContractError("SUPPLIED_ENERGY_CONTRACT_FINGERPRINT_MISMATCH")
        recon=np.array([q.rho_kg_m3*core.thermo(float(t),float(z),c.core())["u"] for t,z in zip(T,y)])
        if not np.allclose(E,recon,rtol=1e-8,atol=1e-6):raise StateContractError("SUPPLIED_ENERGY_TEMPERATURE_COMPOSITION_INCONSISTENT")
        out=E.copy()
    return State(T.copy(),y.copy(),q.rho_kg_m3,q.pressure_reference_pa,out,c.fingerprint,q.boundary,q.declared_source_phase,q.has_liquid,q.has_aerosol,q.has_water,q.has_ice)
def advance(q,dx,dt,c):
    q=initialise(q,c);raw=_core_state(q,q.rhoE_j_m3)
    try:o=core.advance(raw,dx,dt,c.core())
    except Exception as e:raise StateContractError(str(e)) from e
    s=o["state"];T=np.asarray(s.temperature_k,float);y=np.asarray(s.y_nh3,float);E=np.asarray(s.rhoE_j_m3,float)
    if E.shape!=T.shape or not np.all(np.isfinite(E)) or not np.all(np.isfinite(T)) or not np.all(np.isfinite(y)):raise StateContractError("NONFINITE_OR_SHAPE_INVALID_OUTPUT")
    recon=np.array([s.rho_kg_m3*core.thermo(float(t),float(z),c.core())["u"] for t,z in zip(T,y)])
    if not np.all(np.isfinite(recon)) or not np.allclose(E,recon,rtol=1e-8,atol=1e-6):raise StateContractError("OUTPUT_ENERGY_TEMPERATURE_COMPOSITION_INCONSISTENT")
    p=_pdiag(T,y,s.rho_kg_m3,c)
    o["state"]=State(T,y,s.rho_kg_m3,s.pressure_reference_pa,E,c.fingerprint,s.boundary,s.declared_source_phase,s.has_liquid,s.has_aerosol,s.has_water,s.has_ice);o["pressure_diagnostic_pa"]=p;o["qualification"]=False;o["compressible_gravity_interface"]={"required_next_fields":["rho","rho_u","rhoE","rhoY_NH3","EOS_pressure","gravity_source"],"implemented_here":False};return o
