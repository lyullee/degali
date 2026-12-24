"""Audit-only warm098 report-time prefix compression.

Creates no DEGADIS deck and runs no transport.  The raw source is immutable;
this produces a <=40-node *candidate representation* plus explicit integral
errors so that a later engine bridge cannot mistake its terminal guards for
physical leak termination.
"""
from __future__ import annotations
import hashlib, json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
NH3=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
CONTRACT=NH3/'results'/'ress_revision_20261024'/'time_local_source_handoff'/'warm098_contract.json'
OUT=HERE/'result.json'; ARRAY=HERE/'warm098_prefix_7200s_38active.npz'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def integ(t,y): return float(np.trapezoid(y,t))
def pick_knots(t,n):
    # fixed-time stratification preserves the report window and does not
    # privilege late low-rate samples; first/last are always retained.
    return np.unique(np.rint(np.linspace(0,len(t)-1,n)).astype(int))
def main():
 if OUT.exists() or ARRAY.exists(): raise FileExistsError('candidate output exists')
 c=json.loads(CONTRACT.read_text(encoding='utf-8')); z=np.load(c['source_arrays'])
 cutoff=float(c['pipe_window_s']); raw={k:np.asarray(z[k],float) for k in ('time','rate','wc','enthalpy','radius')}
 keep=raw['time']<=cutoff
 if raw['time'][keep][-1] != cutoff: raise RuntimeError('cutoff must be an existing source record')
 full={k:v[keep] for k,v in raw.items()}; idx=pick_knots(full['time'],38)
 comp={k:v[idx] for k,v in full.items()}
 # primitives from contract: NH3 q, mixture q/wc, and reference energy qH/wc.
 def primitives(d):
  q,w,h=d['rate'],d['wc'],d['enthalpy']; t=d['time']
  return {'nh3_mass_kg':integ(t,q),'mixture_mass_kg':integ(t,q/w),'reference_enthalpy_J':integ(t,q*h/w),
          'carrier_mass_kg':integ(t,q/w)-integ(t,q)}
 a,b=primitives(full),primitives(comp)
 audit={k:{'full':a[k],'compressed':b[k],'absolute_error':b[k]-a[k],
           'relative_error':abs(b[k]-a[k])/max(abs(a[k]),1e-300)} for k in a}
 np.savez(ARRAY, **comp, report_window_s=np.array([cutoff]),
          guard_time_s=np.array([cutoff+1.,cutoff+2.]), guard_rate_kg_s=np.array([0.,0.]))
 data={'status':'COMPLETED_AUDIT_ONLY_PREFIX_COMPRESSION','scope':{'raw_source_modified':False,'transport_executed':False,'engine_ready_deck':False,'physical_leak_termination_inferred':False},
 'input':{'contract':str(CONTRACT),'contract_sha256':sha(CONTRACT),'source_sha256':sha(Path(c['source_arrays'])),'raw_points_through_cutoff':int(len(full['time']))},
 'adapter':{'report_window_s':cutoff,'active_nodes':int(len(comp['time'])),'native_tend_rule':'when later bridged, native TEND must be active time[-1]=7200 s; appended two guards are structural only','cutoff_rate_kg_s':float(comp['rate'][-1]),'guard_semantics':'zero guard rows are not source observations and must never be reported as physical leak shutdown'},
 'integral_audit':audit,'output_npz':str(ARRAY),'output_sha256':sha(ARRAY),'limitations':['38-node stratification is an approximation; errors above are not corrected','source wc/enthalpy/radius histories are preserved only at selected knots','requires an explicit Case/SourceTable bridge that does not use a censored raw final row as TEND']}
 OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8'); print(json.dumps(data['integral_audit'],indent=2))
if __name__=='__main__': main()
