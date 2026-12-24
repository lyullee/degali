from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from energy_coupled_diffusion import Contract,ContractError,State,advance,initialise,thermo
ROOT=Path(__file__).resolve().parent
def run(n,cfl=.4):
 dx=1/n;x=(np.arange(n)+.5)*dx;y=.5+.1*np.sin(2*np.pi*x);T=np.full(n,293.15);c=Contract();q=initialise(State(T,y,1.,101325.),c);m0=y.sum()*dx;E0=q.rhoE_j_m3.sum()*dx;t=0.;tf=20.;steps=0;last=None
 while t<tf-1e-15:
  dt=min(cfl*dx*dx/c.D_m2_s,tf-t);last=advance(q,dx,dt,c);q=last["state"];t+=dt;steps+=1
 exact=.5+.1*np.exp(-c.D_m2_s*(2*np.pi)**2*tf)*np.sin(2*np.pi*x)
 return {"N":n,"cfl":cfl,"steps":steps,"L1_y_error":float(np.mean(abs(q.y_nh3-exact))),"species_mass_relative_error":float(abs(q.y_nh3.sum()*dx-m0)/m0),"closed_energy_relative_error":float(abs(q.rhoE_j_m3.sum()*dx-E0)/max(abs(E0),1)),"Jsum_max":float(np.max(abs(last["J_NH3"]+last["J_air"]))),"energy_reconstruction_error_max":last["temperature_reconstruction_error_j_m3"],"T_range_K":[float(q.temperature_k.min()),float(q.temperature_k.max())],"pressure_diagnostic_range_pa":[float(last["pressure_diagnostic_pa"].min()),float(last["pressure_diagnostic_pa"].max())]}
def shift_invariance():
 n=64;dx=1/n;x=(np.arange(n)+.5)*dx;y=.5+.1*np.sin(2*np.pi*x);base=Contract();shift=Contract(h_shift_nh3_j_kg=1e6,h_shift_air_j_kg=-3e5);qa=initialise(State(np.full(n,293.15),y,1.,101325.),base);qb=initialise(State(np.full(n,293.15),y,1.,101325.),shift);dt=.4*dx*dx/base.D_m2_s;oa=advance(qa,dx,dt,base);ob=advance(qb,dx,dt,shift);return {"max_y_difference":float(np.max(abs(oa["state"].y_nh3-ob["state"].y_nh3))),"max_T_difference_K":float(np.max(abs(oa["state"].temperature_k-ob["state"].temperature_k))),"base_energy_balance_abs":float(abs(oa["state"].rhoE_j_m3.sum()-qa.rhoE_j_m3.sum())),"shift_energy_balance_abs":float(abs(ob["state"].rhoE_j_m3.sum()-qb.rhoE_j_m3.sum()))}
def rejects():
 b=dict(temperature_k=np.full(8,293.15),y_nh3=np.full(8,.2),rho_kg_m3=1.,pressure_reference_pa=101325.);cs={"liquid":{"has_liquid":True},"aerosol":{"has_aerosol":True},"water":{"has_water":True},"ice":{"has_ice":True},"phase":{"declared_source_phase":"liquid"},"root":{"temperature_k":np.full(8,199.)}}
 out=[]
 for k,u in cs.items():
  z=dict(b);z.update(u)
  try:initialise(State(**z),Contract());out.append({"case":k,"status":"UNEXPECTED_ACCEPT"})
  except ContractError as e:out.append({"case":k,"status":"REJECTED","reason":str(e)})
 q=initialise(State(**b),Contract()); impossible=State(q.temperature_k,q.y_nh3,q.rho_kg_m3,q.pressure_reference_pa,rhoE_j_m3=np.full(8,thermo(500.,.2,Contract())["u"]+1e5))
 try:advance(impossible,.1,1.,Contract());out.append({"case":"stored_energy_root_above_range","status":"UNEXPECTED_ACCEPT"})
 except ContractError as e:out.append({"case":"stored_energy_root_above_range","status":"REJECTED","reason":str(e)})
 return out
def main():
 rows=[run(n) for n in (32,64,128)]+[run(64,.2)];rej=rejects();data={"candidate":"v31_energy_coupled_diffusion","disclosure":{"D":"NO_EMPIRICAL_NH3_AIR_DIFFUSIVITY_EVIDENCE","constant_density_substep":"does not establish constant pressure/momentum/buoyancy","compressible_flow_qualification":False,"source_handoff_approval":False},"space_time_diffusion":rows,"reference_shift_invariance":shift_invariance(),"rejections":rej,"summary":{"all_rejections":all(x["status"]=="REJECTED" for x in rej),"max_energy_reconstruction_error":max(x["energy_reconstruction_error_max"] for x in rows),"max_closed_energy_error":max(x["closed_energy_relative_error"] for x in rows)}}
 p=ROOT/"energy_coupled_diffusion_audit.json";p.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8");print(json.dumps({"audit":str(p),**data["summary"]},indent=2))
if __name__=="__main__":main()
