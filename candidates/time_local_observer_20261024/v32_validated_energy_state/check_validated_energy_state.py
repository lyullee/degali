from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from validated_energy_state import Contract,State,StateContractError,advance,initialise
ROOT=Path(__file__).resolve().parent
def base(n=16):return State(np.full(n,293.15),.5+.05*np.sin(2*np.pi*(np.arange(n)+.5)/n),1.,101325.)
def rejects():
 c=Contract();q=base();good=initialise(q,c);cases={"nan_energy":State(q.temperature_k,q.y_nh3,q.rho_kg_m3,q.pressure_reference_pa,np.full(16,np.nan),c.fingerprint),"energy_shape":State(q.temperature_k,q.y_nh3,q.rho_kg_m3,q.pressure_reference_pa,np.ones(3),c.fingerprint),"energy_mismatch":State(q.temperature_k,q.y_nh3,q.rho_kg_m3,q.pressure_reference_pa,good.rhoE_j_m3+1000.,c.fingerprint),"fingerprint_missing":State(q.temperature_k,q.y_nh3,q.rho_kg_m3,q.pressure_reference_pa,good.rhoE_j_m3,None),"fingerprint_wrong":State(q.temperature_k,q.y_nh3,q.rho_kg_m3,q.pressure_reference_pa,good.rhoE_j_m3,"wrong"),"pdiag_high":State(q.temperature_k,q.y_nh3,20.,q.pressure_reference_pa),"pure_saturation":State(np.full(16,240.15),np.ones(16),.9,101325.)};out=[]
 for n,z in cases.items():
  try:initialise(z,c);out.append({"case":n,"status":"UNEXPECTED_ACCEPT"})
  except StateContractError as e:out.append({"case":n,"status":"REJECTED","reason":str(e)})
 return out
def valid():
 c=Contract();q=initialise(base(64),c);dx=1/64;dt=.4*dx*dx/c.D_m2_s;o=advance(q,dx,dt,c);return {"explicit_none_initialisation_fingerprint_matches":q.contract_fingerprint==c.fingerprint,"increment_advance_energy_reconstruction":o["temperature_reconstruction_error_j_m3"],"output_fingerprint_matches":o["state"].contract_fingerprint==c.fingerprint,"pdiag_range_pa":[float(o["pressure_diagnostic_pa"].min()),float(o["pressure_diagnostic_pa"].max())],"closed_energy_change_abs":float(abs(o["state"].rhoE_j_m3.sum()-q.rhoE_j_m3.sum()))}
def main():
 r=rejects();v=valid();d={"candidate":"v32_validated_energy_state","disclosure":{"mixture_VLE":False,"pdiag_policy":"bounded ideal-gas diagnostic plus pure-NH3 saturation screen; not NH3-air VLE","source_handoff":False},"malformed_state_regression":r,"valid_initialise_and_increment":v,"summary":{"all_malformed_rejected":all(x["status"]=="REJECTED" for x in r)}};p=ROOT/"validated_energy_state_audit.json";p.write_text(json.dumps(d,indent=2)+"\n");print(json.dumps({"audit":str(p),**d["summary"]},indent=2))
if __name__=="__main__":main()
