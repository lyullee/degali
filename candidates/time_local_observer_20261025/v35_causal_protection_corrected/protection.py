from dataclasses import dataclass
import math,numpy as np
@dataclass(frozen=True)
class Policy:
 threshold:float;sensor_t90_s:float;logic_delay_s:float;closure_s:float;boundary_opening_floor:float
def run(t,c,unmitigated_boundary_rate,p):
 t=np.asarray(t,float);c=np.asarray(c,float);rate=np.asarray(unmitigated_boundary_rate,float).copy()
 if t.ndim!=1 or len(t)<2 or c.shape!=t.shape or rate.shape!=t.shape or np.any(np.diff(t)<=0) or not np.all(np.isfinite(np.r_[t,c,rate])) or np.any(c<0)|np.any(rate<0):raise ValueError('invalid history')
 tau=p.sensor_t90_s/math.log(10);ind=np.zeros_like(c);detect=None
 for i in range(1,len(t)):
  a,b=t[i-1],t[i];x0=ind[i-1];u=c[i-1];end=u+(x0-u)*math.exp(-(b-a)/tau)
  if detect is None and x0<p.threshold<=end and u>p.threshold:detect=a-tau*math.log((p.threshold-u)/(x0-u))
  ind[i]=end
 command=None if detect is None else detect+p.logic_delay_s;opening=np.ones_like(rate)
 if command is not None:
  for i,x in enumerate(t):
   if x>=command:opening[i]=max(p.boundary_opening_floor,1-(1-p.boundary_opening_floor)*(x-command)/p.closure_s)
 return dict(time_s=t,transport_concentration=c.copy(),indicated_concentration=ind,detection_time_s=detect,command_time_s=command,closure_complete_time_s=None if command is None else command+p.closure_s,boundary_opening_factor=opening,mitigated_boundary_rate=rate*opening,scope='boundary opening only; leak/pool residual source physics caller-owned')
