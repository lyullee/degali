"""Limited 1-D conservative ideal-gas mixture Euler demonstrator.

Uses v31 shared NASA calorics. No physical diffusion coefficient, turbulence,
drag, source handoff or multiphase model is present.
"""
from __future__ import annotations
import sys,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"v31_energy_coupled_diffusion"))
import energy_coupled_diffusion as th
class Error(ValueError):pass
def primitive(U,c):
 rho,mom,E,rhoY=map(float,U); y=rhoY/rho
 if not all(math.isfinite(x) for x in U) or rho<=0 or not 0<=y<=1:raise Error("INVALID_CONSERVED_STATE")
 u=mom/rho; target=E/rho-.5*u*u;lo,hi=200.,500.
 if target<th.thermo(lo,y,c)["u"] or target>th.thermo(hi,y,c)["u"]:raise Error("EOS_TEMPERATURE_ROOT_OUT_OF_RANGE")
 for _ in range(70):
  m=(lo+hi)/2
  if th.thermo(m,y,c)["u"]<target:lo=m
  else:hi=m
 T=(lo+hi)/2;p=rho*th.thermo(T,y,c)["R"]*T;cs=math.sqrt((th.thermo(T,y,c)["cp"]/th.thermo(T,y,c)["cv"])*p/rho)
 return rho,u,E,y,T,p,cs
def make(rho,T,u,y,c):
 e=th.thermo(T,y,c)["u"];return np.array([rho,rho*u,rho*(e+.5*u*u),rho*y])
def flux(U,c):
 rho,u,E,y,T,p,a=primitive(U,c);return np.array([rho*u,rho*u*u+p,u*(E+p),rho*y*u]),abs(u)+a
def step(U,dx,dt,c):
 q=np.asarray(U,float);n=len(q);fs=[];sp=[]
 for i in range(n):
  L,R=q[i],q[(i+1)%n];fL,aL=flux(L,c);fR,aR=flux(R,c);a=max(aL,aR);fs.append(.5*(fL+fR)-.5*a*(R-L));sp.append(a)
 if max(sp)*dt/dx>1:raise Error("CFL")
 out=q-dt/dx*(np.asarray(fs)-np.roll(np.asarray(fs),1,axis=0))
 for z in out:primitive(z,c)
 return out
def hydrostatic_residual(rho,p,g,dx):
 return (np.roll(p,-1)-p)/dx-rho*g
