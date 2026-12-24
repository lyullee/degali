from dataclasses import dataclass
import math,numpy as np
@dataclass(frozen=True)
class Policy:
 threshold:float;sensor_t90_s:float;logic_delay_s:float;closure_s:float;boundary_opening_floor:float
 def __post_init__(self):
  if not all(math.isfinite(x) for x in (self.threshold,self.sensor_t90_s,self.logic_delay_s,self.closure_s,self.boundary_opening_floor)) or self.threshold<=0 or self.sensor_t90_s<=0 or self.logic_delay_s<0 or self.closure_s<=0 or not 0<=self.boundary_opening_floor<=1:raise ValueError('invalid policy')
def run(t,c,rate,p,initial_sensor=0.):
 t=np.asarray(t,float);c=np.asarray(c,float);r=np.asarray(rate,float).copy()
 if t.ndim!=1 or len(t)<2 or t[0]!=0 or c.shape!=t.shape or r.shape!=t.shape or not math.isfinite(initial_sensor) or initial_sensor<0 or np.any(np.diff(t)<=0) or not np.all(np.isfinite(np.r_[t,c,r])) or np.any(c<0)|np.any(r<0):raise ValueError('invalid history')
 tau=p.sensor_t90_s/math.log(10);y=np.empty_like(c);y[0]=initial_sensor;detect=0. if initial_sensor>=p.threshold else None
 for i in range(1,len(t)):
  a,b=t[i-1],t[i];u=c[i-1];end=u+(y[i-1]-u)*math.exp(-(b-a)/tau)
  if detect is None and y[i-1]<p.threshold<=end and u>p.threshold:detect=a-tau*math.log((p.threshold-u)/(y[i-1]-u))
  y[i]=end
 cmd=None if detect is None else detect+p.logic_delay_s;f=np.ones_like(r)
 if cmd is not None:
  for i,x in enumerate(t):
   if x>=cmd:f[i]=max(p.boundary_opening_floor,1-(1-p.boundary_opening_floor)*(x-cmd)/p.closure_s)
 out={'time_s':t,'transport_concentration':c.copy(),'indicated_concentration':y,'detection_time_s':detect,'command_time_s':cmd,'closure_complete_time_s':None if cmd is None else cmd+p.closure_s,'boundary_opening_factor':f,'mitigated_boundary_rate':r*f,'scope':'boundary-opening command only; caller owns leak/pool/source physics'}
 return out
