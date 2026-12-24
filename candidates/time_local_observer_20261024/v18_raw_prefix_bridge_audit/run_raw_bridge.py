"""Isolated full-resolution warm098 SourceTable bridge and source-stage audit."""
from __future__ import annotations
import hashlib,json,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;NH3=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가");STRICT=NH3/'results'/'ress_revision_20261023'/'strict_source_candidate'/'degadisx_pkg';CON=NH3/'results'/'ress_revision_20261024'/'time_local_source_handoff'/'warm098_contract.json';OUT=HERE/'result.json';NPZ=HERE/'warm098_raw_prefix_source_table.npz'
sys.path[:0]=[str(STRICT),str(NH3/'src')]
from degadisx.run import run_source
from degadisx.io.inp import SourceTable
from ammonia_risk.degadis_transient_v98a import build_ground_gas_case,DegadisGroundCase
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 if OUT.exists():raise FileExistsError(OUT)
 c=json.loads(CON.read_text());z=np.load(c['source_arrays']);m=z['time']<=7200.;a={k:np.asarray(z[k][m],float) for k in ('time','rate','radius','wc','temp','fracv','enthalpy','rho')};t=a['time'];guards=t[-1]+np.array([1.,2.]);table={k:np.r_[v,[v[-1],v[-1]]] for k,v in a.items()};table['time']=np.r_[t,guards];table['rate']=np.r_[a['rate'],0.,0.];np.savez(NPZ,**table,active_count=np.array([len(t)]),native_tend_s=np.array([t[-1]]))
 settings=DegadisGroundCase(wind_speed_m_s=c['wind_m_s'],wind_height_m=2.,roughness_m=.03,stability_class=4,ambient_temperature_k=c['ambient']['tamb'],relative_humidity_pct=60.,source_temperature_k=float(a['temp'][0]),source_radius_m=float(a['radius'][0]))
 case=build_ground_gas_case(np.array([0.,1.]),np.array([float(a['rate'][0]),float(a['rate'][0])]),settings=settings,title='v18 raw-prefix bridge audit')
 case.source=SourceTable(**table)
 audit={'active_count':int(len(t)),'total_rows':int(len(table['time'])),'native_tend_s':float(case.source.tend),'cutoff_rate_kg_s':float(a['rate'][-1]),'guard_rates':table['rate'][-2:].tolist(),'field_match':{k:bool(np.array_equal(getattr(case.source,k)[:len(t)],a[k])) for k in ('time','rate','radius','wc','temp','fracv','enthalpy','rho')}}
 try:
  src=run_source(case,strict_source=True); audit['run_source']={'status':'COMPLETED','raw_record_count':int(len(src.raw_records)),'retained_vector_count':int(len(src.vectors)),'vector_time_end_s':float(src.vectors.time[-1]),'source_audit':src.source_audit}
 except Exception as e:audit['run_source']={'status':'FAILED_RETAINED','exception_type':type(e).__name__,'message':str(e)}
 data={'status':'COMPLETED_RAW_PREFIX_BRIDGE_AUDIT','scope':{'raw_source_modified':False,'transport_not_run':True,'physical_end_not_inferred':True},'input_sha256':{'contract':sha(CON),'raw':sha(Path(c['source_arrays']))},'source_table_npz':str(NPZ),'source_table_sha256':sha(NPZ),'audit':audit,'thermal_note':'raw temp/rho/fracv/enthalpy are retained exactly in SourceTable; compatibility with native thermo closure is not yet validated'};OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2));print(json.dumps(data,indent=2))
if __name__=='__main__':main()
