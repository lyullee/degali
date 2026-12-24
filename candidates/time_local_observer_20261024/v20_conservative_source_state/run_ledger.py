"""Causal conservative source-state transition; deliberately no dense-gas closure."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;NH3=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가");C=NH3/'results'/'ress_revision_20261024'/'time_local_source_handoff'/'warm098_contract.json';OUT=HERE/'result.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def replay(t,q,w,h,stop):
 mask=t<=stop;t,q,w,h=t[mask],q[mask],w[mask],h[mask];dt=np.diff(t);qm=(q[:-1]+q[1:])/2;wm=(w[:-1]+w[1:])/2;hm=(h[:-1]+h[1:])/2
 return {'time_s':float(stop),'nh3_kg':float(np.sum(dt*qm)),'total_kg':float(np.sum(dt*qm/wm)),'dry_air_plus_water_kg':float(np.sum(dt*qm/wm)-np.sum(dt*qm)),'reference_enthalpy_J':float(np.sum(dt*qm*hm/wm)),'source_knots_used':int(len(t))}
def main():
 if OUT.exists():raise FileExistsError(OUT)
 c=json.loads(C.read_text());z=np.load(c['source_arrays']);t,q,w,h=[np.asarray(z[k],float) for k in('time','rate','wc','enthalpy')];a=replay(t,q,w,h,7200.);q2=q.copy();q2[t>7200]*=3;b=replay(t,q2,w,h,7200.);data={'status':'COMPLETED_CAUSAL_CONSERVATIVE_SOURCE_LEDGER','scope':{'dense_gas_momentum_closure':False,'buoyancy_closure':False,'phase_or_humidity_closure':False,'spatial_receptor_prediction':False},'equations':['dM_NH3/dt=q(t)','dM_total/dt=q(t)/w_NH3(t)','dE_ref/dt=q(t)H_ref(t)/w_NH3(t)'],'same_past_future_regression':{'future_change':'q(t>7200)*=3','state_at_7200_a':a,'state_at_7200_b':b,'bitwise_equal':a==b},'input_hashes':{'contract':sha(C),'source':sha(Path(c['source_arrays']))},'unimplemented':['shallow-layer momentum','entrainment','density/buoyancy','NH3-water condensation/absorption','energy closure to EOS','receptor C(t), dose, detection']};OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2));print(json.dumps(data['same_past_future_regression'],indent=2))
if __name__=='__main__':main()
