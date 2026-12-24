"""Contract-equivalent q,w,H primitive compression (audit only)."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;NH3=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가");C=NH3/'results'/'ress_revision_20261024'/'time_local_source_handoff'/'warm098_contract.json';OUT=HERE/'result.json'
X,W=np.polynomial.legendre.leggauss(16);U=(X+1)/2;W=W/2
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def primitive(t,q,w,h):
 # Contract: each q,w,H linear in time, then q/w and qH/w derived.
 dt=np.diff(t);qv=q[:-1,None]+np.diff(q)[:,None]*U;wv=w[:-1,None]+np.diff(w)[:,None]*U;hv=h[:-1,None]+np.diff(h)[:,None]*U
 return np.array([np.sum(dt*np.sum(W*qv,axis=1)),np.sum(dt*np.sum(W*qv/wv,axis=1)),np.sum(dt*np.sum(W*(qv/wv-qv),axis=1)),np.sum(dt*np.sum(W*qv*hv/wv,axis=1))])
def score(t,q,w,h,i,j,total):
 v=primitive(t[[i,j]],q[[i,j]],w[[i,j]],h[[i,j]]);exact=primitive(t[i:j+1],q[i:j+1],w[i:j+1],h[i:j+1]);return float(np.sum(np.abs(v-exact)/np.maximum(np.abs(total),1e-300)))
def choose(t,q,w,h,n):
 total=primitive(t,q,w,h);k=[0,len(t)-1]
 while len(k)<n:
  best=None
  for a,b in zip(k[:-1],k[1:]):
   if b-a<2:continue
   before=score(t,q,w,h,a,b,total)
   for m in np.unique(np.linspace(a+1,b-1,min(61,b-a-1)).round().astype(int)):
    gain=before-score(t,q,w,h,a,m,total)-score(t,q,w,h,m,b,total)
    if best is None or gain>best[0]:best=(gain,m)
  if best is None:break
  k.append(best[1]);k.sort()
 return np.array(k),total
def main():
 if OUT.exists():raise FileExistsError(OUT)
 c=json.loads(C.read_text(encoding='utf-8'));z=np.load(c['source_arrays']);m=z['time']<=7200.;t,q,w,h,r=[np.asarray(z[k][m],float) for k in ('time','rate','wc','enthalpy','radius')];out={}
 for n in (20,30,38):
  ix,total=choose(t,q,w,h,n);got=primitive(t[ix],q[ix],w[ix],h[ix]);names=('nh3_mass_kg','mixture_mass_kg','carrier_mass_kg','reference_enthalpy_J');audit={name:{'full':float(a),'compressed':float(b),'absolute_error':float(b-a),'relative_error':float(abs(b-a)/max(abs(a),1e-300))}for name,a,b in zip(names,total,got)};p=HERE/f'warm098_contract_prefix_{n}active.npz';np.savez(p,time=t[ix],rate=q[ix],wc=w[ix],enthalpy=h[ix],radius=r[ix],report_window_s=np.array([7200.]),guard_time_s=np.array([7201.,7202.]),guard_rate_kg_s=np.array([0.,0.]));out[str(n)]={'audit':audit,'npz':str(p),'sha256':sha(p),'cutoff_rate_kg_s':float(q[ix][-1])}
 data={'status':'COMPLETED_CONTRACT_EQUIVALENT_PREFIX_AUDIT','scope':{'raw_modified':False,'transport_executed':False,'engine_ready':False,'cutoff_positive_rate_preserved':bool(q[-1]>0)},'method':'Gauss16 segment integration with q,w,H independently linear, then q/w and qH/w; greedy split minimizes four normalized primitive residuals','contract_sha256':sha(C),'source_sha256':sha(Path(c['source_arrays'])),'results':out,'guard_rule':'guards structural; native TEND must be active cutoff, not guard/event termination'};OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps({n:{k:v['relative_error']for k,v in x['audit'].items()}for n,x in out.items()},indent=2))
if __name__=='__main__':main()
