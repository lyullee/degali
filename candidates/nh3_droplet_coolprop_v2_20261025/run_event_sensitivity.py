"""Independent event-location sensitivity cases, not physical validation."""
from __future__ import annotations
import argparse,hashlib,json
from pathlib import Path
from nh3_droplet_events import AmbientDryAir,EventLocatedNH3Droplet
HERE=Path(__file__).resolve().parent
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(*,dt,df=1,film='ambient',stefan='none',velocity=0):
 a=AmbientDryAir(temperature_K=260,pressure_Pa=101325,relative_velocity_m_s=velocity,diffusivity_ref_m2_s=2.8e-5*df)
 m=EventLocatedNH3Droplet(a,initial_temperature_K=200,initial_diameter_m=2.5e-4,film_temperature_model=film,stefan_correction=stefan)
 raw=m.run_with_events(until_s=.2,dt_s=dt)
 # Preserve terminal evidence and final state; individual-step histories
 # are intentionally omitted from this sensitivity summary.
 return {'terminal':raw['terminal'],'final':raw['final'],'energy_residual_J':raw['energy_residual_J'],
         'step_count':len(raw['rows']),'film_temperature_model':raw['film_temperature_model'],
         'stefan_correction':raw['stefan_correction'],'scope_withheld':raw['scope_withheld']}
def main():
 p=argparse.ArgumentParser();p.add_argument('--case',choices=('all','dt','film','stefan_diffusivity'),required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();rows={}
 if a.case in ('all','dt'):rows['dt']=[{'dt_s':x,'result':run(dt=x)} for x in (.002,.001,.0005)]
 if a.case in ('all','film'):rows['film']=[{'model':x,'result':run(dt=.001,film=x)} for x in ('ambient','one_third')]
 if a.case in ('all','stefan_diffusivity'):rows['stefan_diffusivity']=[{'D_factor':d,'stefan':s,'result':run(dt=.001,df=d,stefan=s,velocity=3)} for d in (.8,1,1.2) for s in ('none','abramzon_sirignano_screen')]
 out={'status':'EVENT_SENSITIVITY_SCENARIOS_NOT_SOLID_SPRAY_FIELD_VALIDATED','results':rows,'candidate_sha256':{str(x):h(x) for x in (HERE/'nh3_droplet_events.py',HERE/'run_event_sensitivity.py')},'scope':'D factors are scenarios, not empirical uncertainty priors; event boundary is closure support boundary, not freezing evidence'}
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
if __name__=='__main__':main()
