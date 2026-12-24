import json,math,numpy as np
from pathlib import Path
from protection import Policy,run
ROOT=Path(__file__).resolve().parent;p=Policy(.04,2,3,4,.1);exact=5+2*math.log(2)/math.log(10)
def fixture(dt,end=30,ongoing=True):
 t=np.arange(0,end+1e-12,dt);c=np.where(t>=5,.08,0.);q=np.ones_like(t) if ongoing else np.zeros_like(t);return t,c,q
def main():
 rows=[]
 for dt in (1.,.5,.25):
  t,c,q=fixture(dt);before=q.copy();a=run(t,c,q,p);b=run(t,c,q,p);rows.append({'dt':dt,'detection':a['detection_time_s'],'detection_error':abs(a['detection_time_s']-exact),'repeat_identical':bool(np.array_equal(a['mitigated_boundary_rate'],b['mitigated_boundary_rate'])),'input_unchanged':bool(np.array_equal(q,before))})
 t,c,q=fixture(1);future=c.copy();future[t>20]=.9;a=run(t,c,q,p);b=run(t,future,q,p);mask=t<=20;post=np.where(t>=a['closure_complete_time_s'])[0][0]
 zt,zc,zq=fixture(1,ongoing=False);zero=run(zt,zc*0,zq,p)
 d={'candidate':'v35_causal_protection_corrected','disclosure':{'native_transport_replacement':False,'NH3_field_validation':False,'residual_leak_claim':False},'analytic_detection_s':exact,'refinement':rows,'prefix':{'past_indicated_identical':bool(np.array_equal(a['indicated_concentration'][mask],b['indicated_concentration'][mask])),'past_detection_identical':a['detection_time_s']==b['detection_time_s']},'boundary_opening':{'floor':float(a['boundary_opening_factor'][post]),'post_closure_boundary_rate':float(a['mitigated_boundary_rate'][post]),'unmitigated_rate':float(q[post])},'zero_source':{'detection':zero['detection_time_s'],'output_rate_max':float(zero['mitigated_boundary_rate'].max())}}
 enc=lambda x: bool(x) if isinstance(x,np.bool_) else float(x)
 (ROOT/'audit.json').write_text(json.dumps(d,indent=2,default=enc)+'\n');print(json.dumps(d,indent=2,default=enc))
if __name__=='__main__':main()
