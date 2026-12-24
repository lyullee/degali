import numpy as np,math,json
from pathlib import Path
from protection import Policy,run
def main():
 bad=[dict(threshold=float('nan'),sensor_t90_s=2,logic_delay_s=3,closure_s=4,boundary_opening_floor=.1),dict(threshold=.04,sensor_t90_s=0,logic_delay_s=3,closure_s=4,boundary_opening_floor=.1),dict(threshold=.04,sensor_t90_s=2,logic_delay_s=-1,closure_s=4,boundary_opening_floor=.1),dict(threshold=.04,sensor_t90_s=2,logic_delay_s=3,closure_s=0,boundary_opening_floor=.1),dict(threshold=.04,sensor_t90_s=2,logic_delay_s=3,closure_s=4,boundary_opening_floor=1.5)];rej=[]
 for x in bad:
  try:Policy(**x);rej.append(False)
  except ValueError:rej.append(True)
 t=np.arange(0,31.);c=np.where(t>=5,.08,0.);o=run(t,c,np.ones_like(t),Policy(.04,2,3,4,.1));d={'invalid_policy_all_rejected':all(rej),'detection':o['detection'],'analytic':5+2*math.log(2)/math.log(10),'nonzero_time_rejected':False}
 try:run(t+1,c,np.ones_like(t),Policy(.04,2,3,4,.1))
 except ValueError:d['nonzero_time_rejected']=True
 Path('audit.json').write_text(json.dumps(d,indent=2));print(json.dumps(d,indent=2))
if __name__=='__main__':main()
