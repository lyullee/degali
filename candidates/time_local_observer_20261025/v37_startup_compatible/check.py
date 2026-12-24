import numpy as np,json
from pathlib import Path
from protection import Policy,run
def main():
 p=Policy(.04,2,3,4,.1);t=np.arange(0,11.);o=run(t,np.zeros_like(t),np.ones_like(t),p,initial_sensor=.08);keys={'detection_time_s','command_time_s','closure_complete_time_s','mitigated_boundary_rate','boundary_opening_factor'};d={'startup_detection':o['detection_time_s'],'startup_command':o['command_time_s'],'schema_keys_present':keys.issubset(o),'opening_scope':o['scope']};Path('audit.json').write_text(json.dumps(d,indent=2));print(json.dumps(d,indent=2))
if __name__=='__main__':main()
