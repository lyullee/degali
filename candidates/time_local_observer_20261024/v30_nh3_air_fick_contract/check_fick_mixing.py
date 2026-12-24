"""Analytic diffusion and balance diagnostics; no field-physics claim."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from fick_mixing import DiffusionContract,GasState,TransportContractError,advance_diffusion,advance_constant_density_advection_diffusion,face_fluxes,species_enthalpies
ROOT=Path(__file__).resolve().parent; D=DiffusionContract()
def run_sine(n,cfl=.4):
    L=1.;dx=L/n;x=(np.arange(n)+.5)*dx;y0=.5+.1*np.sin(2*np.pi*x/L);q=GasState(293.15,101325.,1.0,y0);tfinal=20.;t=0.;steps=0; m0=y0.sum()*dx
    while t<tfinal-1e-15:
        dt=min(cfl*dx*dx/D.diffusivity_m2_s,tfinal-t);out=advance_diffusion(q,dx,dt,D);q=out["state"];t+=dt;steps+=1
    exact=.5+.1*np.exp(-D.diffusivity_m2_s*(2*np.pi/L)**2*tfinal)*np.sin(2*np.pi*x/L); f=face_fluxes(q,dx,D);h=species_enthalpies(q.temperature_k); e_density=q.density_kg_m3*(q.y_nh3*h["NH3"]+(1-q.y_nh3)*h["air"])
    return {"N":n,"steps":steps,"time_s":t,"L1_y_error":float(np.mean(abs(q.y_nh3-exact))),"species_mass_relative_error":float(abs(q.y_nh3.sum()*dx-m0)/m0),"J_sum_max":float(np.max(abs(f["J_NH3"]+f["J_air"]))),"total_energy_flux_divergence_sum":float(np.sum(out["cell_energy_change_j_m3"])*dx),"total_reference_energy_j_m2":float(e_density.sum()*dx),"min_y":float(q.y_nh3.min()),"max_y":float(q.y_nh3.max())}
def reference_balance():
    n=64;dx=1/n;y=.5+.1*np.sin(2*np.pi*(np.arange(n)+.5)/n);q=GasState(293.15,101325.,1.,y);dt=.4*dx*dx/D.diffusivity_m2_s;out=advance_diffusion(q,dx,dt,D);shift_nh3=1e6;shift_air=-3e5;h=species_enthalpies(q.temperature_k);E0=np.sum(y*(h["NH3"]+shift_nh3)+(1-y)*(h["air"]+shift_air))*dx;yn=out["state"].y_nh3;E1=np.sum(yn*(h["NH3"]+shift_nh3)+(1-yn)*(h["air"]+shift_air))*dx;return {"shifted_closed_domain_energy_balance_error":float(abs(E1-E0-np.sum(out["cell_energy_change_j_m3"])*dx)),"common_shift_flux_change_max":float(np.max(abs((h["NH3"]+5e5)*out["J_NH3"]+(h["air"]+5e5)*out["J_air"]-out["energy_flux"])))}
def rejections():
    base=dict(temperature_k=293.15,pressure_pa=101325.,density_kg_m3=1.,y_nh3=np.full(8,.2));cases={"liquid":{"has_liquid":True},"aerosol":{"has_aerosol":True},"water":{"has_water":True},"ice":{"has_ice":True},"phase":{"declared_source_phase":"liquid"},"bad_y":{"y_nh3":np.array([-.1]*8)},"unstable_dt":{}}
    ans=[]
    for name,u in cases.items():
      kw=dict(base);kw.update(u)
      try:
        q=GasState(**kw);advance_diffusion(q,.1,3000. if name=="unstable_dt" else 1.,D);ans.append({"case":name,"status":"UNEXPECTED_ACCEPT"})
      except TransportContractError as e:ans.append({"case":name,"status":"REJECTED","reason":str(e)})
    return ans
def advection_status():
    q=GasState(293.15,101325.,1.,.5+.01*np.sin(2*np.pi*(np.arange(32)+.5)/32));dx=1/32;dt=.2*dx*dx/D.diffusivity_m2_s;out=advance_constant_density_advection_diffusion(q,dx,dt,.0005,D);return {"status":"CONSTANT_DENSITY_SCALAR_EXECUTED_NOT_COMPRESSIBLE_QUALIFIED","advection_cfl":out["constant_density_advection_cfl"],"compressible_advection_qualification":out["compressible_advection_qualification"]}
def main():
    sine=[run_sine(n) for n in (32,64,128)];rej=rejections();data={"candidate":"v30_nh3_air_fick_contract","diffusion_contract":{"D_m2_s":D.diffusivity_m2_s,"model_id":D.model_id,"evidence_id":D.evidence_id,"physical_qualification":False},"disclosure":{"constant_D":"numerical benchmark only; no empirical NH3-air diffusivity validation","constant_density":"does not prove constant pressure, buoyancy, or compressible advection","source_handoff_approval":False,"field_approval":False},"periodic_sine_analytic_diffusion":sine,"reference_energy_balance":reference_balance(),"rejections":rej,"advection_status":advection_status(),"summary":{"all_rejections":all(x["status"]=="REJECTED" for x in rej),"L1_errors":[x["L1_y_error"] for x in sine],"max_J_sum":max(x["J_sum_max"] for x in sine),"max_species_mass_error":max(x["species_mass_relative_error"] for x in sine)}}
    p=ROOT/"fick_mixing_audit.json";p.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8");print(json.dumps({"audit":str(p),**data["summary"]},indent=2))
if __name__=="__main__":main()
