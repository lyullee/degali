"""Read-only adaptive compression of the censored warm098 7200-s prefix."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; NH3=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
CONTRACT=NH3/'results'/'ress_revision_20261024'/'time_local_source_handoff'/'warm098_contract.json'; OUT=HERE/'result.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def trap(t,y):return float(np.trapezoid(y,t))
def fluxes(z):
 q,w,h=z['rate'],z['wc'],z['enthalpy'];return np.vstack((q,q/w,q/w-q,q*h/w)).T
def segment_score(t,f,i,j,global_i):
 exact=np.trapezoid(f[i:j+1],t[i:j+1],axis=0); approx=(t[j]-t[i])*(f[i]+f[j])/2
 return float(np.sum(np.abs(exact-approx)/np.maximum(np.abs(global_i),1e-300)))
def choose(t,f,n):
 gi=np.trapezoid(f,t,axis=0);knots=[0,len(t)-1]
 while len(knots)<n:
  best=None
  for a,b in zip(knots[:-1],knots[1:]):
   if b-a<2:continue
   before=segment_score(t,f,a,b,gi); candidates=np.unique(np.linspace(a+1,b-1,min(41,b-a-1)).round().astype(int))
   for m in candidates:
    after=segment_score(t,f,a,m,gi)+segment_score(t,f,m,b,gi);gain=before-after
    if best is None or gain>best[0]:best=(gain,m)
  if best is None:break
  knots.append(best[1]);knots.sort()
 return np.array(knots)
def audit(t,f,idx):
 full=np.trapezoid(f,t,axis=0); comp=np.trapezoid(f[idx],t[idx],axis=0)
 names=('nh3_mass_kg','mixture_mass_kg','carrier_mass_kg','reference_enthalpy_J')
 return {n:{'full':float(a),'compressed':float(b),'absolute_error':float(b-a),'relative_error':float(abs(b-a)/max(abs(a),1e-300))} for n,a,b in zip(names,full,comp)}
def main():
 if OUT.exists():raise FileExistsError(OUT)
 c=json.loads(CONTRACT.read_text(encoding='utf-8'));z=np.load(c['source_arrays']);mask=z['time']<=7200.;raw={k:np.asarray(z[k][mask],float) for k in ('time','rate','wc','enthalpy','radius')};f=fluxes(raw)
 results={}
 for n in (20,30,38):
  idx=choose(raw['time'],f,n);comp={k:v[idx] for k,v in raw.items()};path=HERE/f'warm098_prefix_7200s_{n}active.npz';np.savez(path,**comp,report_window_s=np.array([7200.]),guard_time_s=np.array([7201.,7202.]),guard_rate_kg_s=np.array([0.,0.]));results[str(n)]={'active_nodes':int(len(idx)),'integral_audit':audit(raw['time'],f,idx),'output_npz':str(path),'sha256':sha(path),'cutoff_rate_kg_s':float(comp['rate'][-1]),'selected_time_s':comp['time'].tolist()}
 data={'status':'COMPLETED_ADAPTIVE_FLUX_COMPRESSION_AUDIT','scope':{'raw_source_modified':False,'transport_executed':False,'engine_ready':False,'physical_termination_inferred':False},'input':{'contract_sha256':sha(CONTRACT),'source_sha256':sha(Path(c['source_arrays'])),'raw_prefix_points':int(len(raw['time']))},'method':'greedy interval splitting minimizing summed normalized trapezoidal error in q, q/wc, q/wc-q, q*enthalpy/wc','results':results,'native_bridge_contract':{'representable_with_current_build_ground_gas_case':'time and NH3 rate only; fixed radius/wc/temp plus recomputed enthalpy','not_representable':'time-varying radius, wc, contract enthalpy, or explicit carrier flux','needed_change':'new read-only Case/SourceTable bridge must pass selected time,radius,wc,enthalpy and add structural guards after active cutoff; native TEND remains active[-1]'},'guard_rule':'appended zero rows are structural only; cutoff rate remains positive source observation and no event termination is inferred'}
 OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps({n:{k:v['relative_error'] for k,v in x['integral_audit'].items()} for n,x in results.items()},indent=2))
if __name__=='__main__':main()
