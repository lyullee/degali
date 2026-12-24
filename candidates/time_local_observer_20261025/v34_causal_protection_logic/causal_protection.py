"""Causal detector/logic/valve layer; caller supplies native transport C(t)."""
from dataclasses import dataclass
import math,numpy as np
@dataclass(frozen=True)
class Policy:
 threshold:float; sensor_t90_s:float; logic_delay_s:float; closure_s:float; residual_fraction:float
 def __post_init__(self):
  if not all(math.isfinite(x) for x in (self.threshold,self.sensor_t90_s,self.logic_delay_s,self.closure_s,self.residual_fraction)) or self.threshold<=0 or self.sensor_t90_s<=0 or self.logic_delay_s<0 or self.closure_s<=0 or not 0<=self.residual_fraction<=1:raise ValueError('invalid policy')
def run(time_s,transport_concentration,unmitigated_rate,policy):
 t=np.asarray(time_s,float);c=np.asarray(transport_concentration,float);q=np.asarray(unmitigated_rate,float)
 if t.ndim!=1 or len(t)<2 or c.shape!=t.shape or q.shape!=t.shape or not np.all(np.isfinite(np.r_[t,c,q])) or np.any(np.diff(t)<=0) or np.any(c<0) or np.any(q<0):raise ValueError('invalid causal history')
 tau=policy.sensor_t90_s/math.log(10);ind=np.zeros_like(c);command=None;factor=np.ones_like(q)
 for i in range(1,len(t)):
  dt=t[i]-t[i-1];ind[i]=c[i]+(ind[i-1]-c[i])*math.exp(-dt/tau)
  if command is None and ind[i]>=policy.threshold:command=t[i]+policy.logic_delay_s
  if command is not None and t[i]>=command:
   factor[i]=max(policy.residual_fraction,1-(1-policy.residual_fraction)*(t[i]-command)/policy.closure_s)
  q[i]*=factor[i]
 return dict(time_s=t,transport_concentration=c,indicated_concentration=ind,command_time_s=command,closure_complete_time_s=None if command is None else command+policy.closure_s,source_factor=factor,mitigated_rate=q)
