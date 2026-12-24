"""Exact piecewise-linear causal source ledger; no transport/EOS closure."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;N=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가");C=N/'results'/'ress_revision_20261024'/'time_local_source_handoff'/'warm098_contract.json';OUT=HERE/'result_v2.json';X,W=np.polynomial.legendre.leggauss(32);U=(X+1)/2;W=W/2
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prefix(t,*a,stop):
 if not(np.all(np.diff(t)>0) and np.all(np.isfinite(t)) and 0<stop<=t[-1]):raise ValueError('invalid time/stop')
 i=np.searchsorted(t,stop); tt=np.r_[t[:i],stop] if t[i-1]!=stop else t[:i]
 return (tt,)+tuple(np.interp(tt,t,v) for v in a)
def led(t,q,w,h):
 if np.any(w<=0) or not all(np.all(np.isfinite(x))for x in(t,q,w,h)):raise ValueError('invalid primitives')
 dt=np.diff(t);Q=q[:-1,None]+np.diff(q)[:,None]*U;Z=w[:-1,None]+np.diff(w)[:,None]*U;H=h[:-1,None]+np.diff(h)[:,None]*U
 return np.array([np.sum(dt*np.sum(W*Q,1)),np.sum(dt*np.sum(W*Q/Z,1)),np.sum(dt*np.sum(W*(Q/Z-Q),1)),np.sum(dt*np.sum(W*Q*H/Z,1))])
def main():
 c=json.loads(C.read_text());z=np.load(c['source_arrays']);t,q,w,h=[np.asarray(z[k],float)for k in('time','rate','wc','enthalpy')];stop=180.09375;tt,qq,ww,hh=prefix(t,q,w,h,stop=stop);a=led(tt,qq,ww,hh); ti=np.searchsorted(t,stop);tf=np.r_[t[:ti],stop,t[ti:]];qf=np.r_[q[:ti],np.interp(stop,t,q),q[ti:]];wf=np.r_[w[:ti],np.interp(stop,t,w),w[ti:]];hf=np.r_[h[:ti],np.interp(stop,t,h),h[ti:]];qf[tf>stop]*=3;tb,qb,wb,hb=prefix(tf,qf,wf,hf,stop=stop);b=led(tb,qb,wb,hb)
 names=['nh3_kg','mixture_kg','carrier_kg','legacy_reference_energy_J'];data={'status':'COMPLETED_EXACT_CAUSAL_LEDGER','semantics':{'rate':'NH3 kg/s','wc':'NH3 mass fraction','enthalpy':'legacy-reference J/kg mixture; not EOS enthalpy','receiving_EOS_ready':False},'stop_s':stop,'state_a':dict(zip(names,map(float,a))),'state_future_changed_after_stop':dict(zip(names,map(float,b))),'bitwise_same_past':bool(np.array_equal(a,b)),'validation':{'gauss_order':32,'boundary_inserted':bool(tt[-1]==stop),'source_hash':sha(Path(c['source_arrays'])),'contract_hash':sha(C)},'unimplemented':['transport','dense-gas momentum','entrainment','EOS energy/density','phase/absorption','receptor C(t)']};OUT.write_text(json.dumps(data,indent=2));print(json.dumps(data,indent=2))
if __name__=='__main__':main()
