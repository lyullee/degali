import json,numpy as np
from pathlib import Path
from causal_protection import Policy,run
ROOT=Path(__file__).resolve().parent;p=Policy(.04,2.,3.,4.,.1)
def history(dt,end=30):
 t=np.arange(0,end+1e-9,dt);c=np.where((t>=5)&(t<16),.08,0.);q=np.where(t<end,1.,0.);return t,c,q
def main():
 t,c,q=history(1);a=run(t,c,q,p);cb=c.copy();cb[t>20]=.9;b=run(t,cb,q,p);mask=t<=20
 t2,c2,q2=history(.5);fine=run(t2,c2,q2,p);zero=run(t,np.zeros_like(c),q,p);miss=run(t,c,q,Policy(.9,2,3,4,.1));res=a['mitigated_rate'];d={'candidate':'v34_causal_protection_logic','disclosure':{'transport':'caller-owned native C(t); no Gaussian/toy transport replacement','NH3_field_validation':False},'prefix':{'past_C_identical':bool(np.array_equal(a['transport_concentration'][mask],b['transport_concentration'][mask])),'past_indicated_identical':bool(np.array_equal(a['indicated_concentration'][mask],b['indicated_concentration'][mask])),'past_command_identical':a['command_time_s']==b['command_time_s']},'events':{'command_time_s':a['command_time_s'],'closure_complete_time_s':a['closure_complete_time_s'],'residual_factor':float(a['source_factor'][-1]),'post_closure_residual_rate':float(res[-1])},'time_refinement':{'dt1_command':a['command_time_s'],'dt0p5_command':fine['command_time_s'],'difference_s':abs(a['command_time_s']-fine['command_time_s'])},'edge_cases':{'no_release_command':zero['command_time_s'],'no_detection_command':miss['command_time_s'],'residual_after_closure':float(res[-1])}}
 encoder=lambda value: bool(value) if isinstance(value,np.bool_) else float(value)
 (ROOT/'causal_protection_audit.json').write_text(json.dumps(d,indent=2,default=encoder)+'\n');print(json.dumps(d,indent=2,default=encoder))
if __name__=='__main__':main()
