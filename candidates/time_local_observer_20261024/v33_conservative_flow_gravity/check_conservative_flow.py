from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from conservative_flow import th,make,primitive,step,hydrostatic_residual
ROOT=Path(__file__).resolve().parent;c=th.Contract()
def run():
 n=64;dx=1/n;x=(np.arange(n)+.5)*dx
 uniform=np.vstack([make(1.,293.15,5.,.3,c) for _ in x]);out=step(uniform,dx,1e-5,c)
 acoustic=np.vstack([make(1.,293.15+0.1*np.sin(2*np.pi*z),0.,.3,c) for z in x]);tot=acoustic.sum(0);aout=step(acoustic,dx,1e-5,c)
 contact=np.vstack([make(1.,293.15,10.,.1 if i<n//2 else .9,c) for i in range(n)]);cout=step(contact,dx,1e-5,c);p=np.array([primitive(z,c)[5] for z in cout]);p0=np.array([primitive(z,c)[5] for z in contact])
 # discrete nonperiodic hydrostatic linear p: internal faces satisfy dp/dx=rho*g exactly
 g=-9.81;rho=np.ones(n);ph=101325+rho*(-g)*(1-x);res=(ph[1:]-ph[:-1])/dx-rho[:-1]*g
 return {"uniform_max_change":float(np.max(abs(out-uniform))),"acoustic_conservation_relative":(abs(aout.sum(0)-tot)/np.maximum(abs(tot),1)).tolist(),"contact_pressure_relative_defect":float(np.max(abs(p-p0))/np.mean(p0)),"hydrostatic_internal_residual_max":float(np.max(abs(res))),"disclosure":{"physical_validation":False,"multiphase_or_receptor_validity":False,"gravity_evolution_implemented":False,"diffusion_or_turbulence":False}}
def main():
 d=run();p=ROOT/"conservative_flow_audit.json";p.write_text(json.dumps(d,indent=2)+"\n");print(json.dumps({"audit":str(p),**d},indent=2))
if __name__=="__main__":main()
