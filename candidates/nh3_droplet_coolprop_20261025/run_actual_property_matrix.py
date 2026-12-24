"""NuRION-ready actual-NH3-property screen; no field concentration claim."""
from __future__ import annotations
import argparse, hashlib, json, os
from pathlib import Path
import sys, time

HERE=Path(__file__).resolve().parent
STUDY=Path(os.environ.get("RESS_STUDY_ROOT",r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가"))
if str(HERE) not in sys.path: sys.path.insert(0,str(HERE))
from nh3_droplet_coolprop import AmbientDryAir, CoolPropNH3, CoolPropNH3DryAirDroplet, PhysicalScopeError

SPEC=HERE/'actual_property_matrix_spec.json'
SCREEN=Path(os.environ.get("RESS_DROPLET_PROPERTY_SCREEN",STUDY/'results/ress_revision_20261024/droplet_property_consistency_screen_20261025.json'))
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def run(tl,ta,p,d,until,dt):
    m=CoolPropNH3DryAirDroplet(AmbientDryAir(temperature_K=ta,pressure_Pa=p),initial_temperature_K=tl,initial_diameter_m=d)
    return m.run(until_s=until,dt_s=dt)
def consistent(spec):
    if not SCREEN.is_file(): raise FileNotFoundError(f'missing property screen: {SCREEN}')
    published=json.loads(SCREEN.read_text(encoding='utf-8'))
    s=spec['screen_case']; state=CoolPropNH3.saturation(s['liquid_temperature_K'])
    # Current screen is an evidence fixture; require exact value agreement to
    # avoid declaring a different CoolProp state/property path as comparable.
    expected={'saturation_pressure_Pa':state.pressure_Pa,'saturated_liquid_density_kg_m3':state.liquid_density_kg_m3,'saturated_liquid_cp_J_kg_K':state.liquid_cp_J_kg_K,'saturated_liquid_h_J_kg':state.liquid_enthalpy_J_kg,'saturated_vapour_h_J_kg':state.vapour_enthalpy_J_kg}
    reference=next(item for item in published['reference_properties'] if item['temperature_K']==s['liquid_temperature_K'])
    errors={key:(expected[key]-reference[key])/reference[key] for key in expected}
    if max(abs(x) for x in errors.values())>spec['criteria']['property_relative_error_max']:
        raise AssertionError('CoolProp property path does not match the declared property-consistency screen')
    row={k:published[k] for k in ('ambient_reference_K','pressure_Pa','legacy_constant_cp_J_kg_K') if k in published}
    return {'property_screen_sha256':digest(SCREEN),'screen_metadata':row,'coolprop_state':expected,'relative_errors_to_screen':errors,
            'comparison':'screen values are evidence only; no model-to-experiment validation'}
def grid(spec,criteria):
    g=spec['dry_air_grid'];rows=[]
    for tl in g['liquid_temperature_K']:
      for ta in g['ambient_temperature_K']:
       for d in g['diameter_m']:
        out=run(tl,ta,g['pressure_Pa'],d,g['until_s'],g['dt_s'])
        assert abs(out['energy_residual_J'])<=criteria['energy_residual_abs_J_max']
        rows.append({'liquid_temperature_K':tl,'ambient_temperature_K':ta,'diameter_m':d,'final_diameter_m':out['final']['liquid_mass_kg'] and out['rows'][-1]['diameter_m'],'final_temperature_K':out['final']['temperature_K'],'vapour_mass_kg':out['final']['vapour_mass_kg'],'energy_residual_J':out['energy_residual_J']})
    return {'rows':rows,'interpretation':'property/numerical execution range, not calibrated NH3 droplet validation'}
def refinement(spec,criteria):
    r=spec['refinement'];rows=[]
    for dt in r['dt_s']:
        out=run(r['liquid_temperature_K'],r['ambient_temperature_K'],r['pressure_Pa'],r['diameter_m'],r['until_s'],dt)
        assert abs(out['energy_residual_J'])<=criteria['energy_residual_abs_J_max']
        rows.append({'dt_s':dt,'final_diameter_m':out['rows'][-1]['diameter_m'],'final_temperature_K':out['final']['temperature_K'],'energy_residual_J':out['energy_residual_J']})
    finest=rows[-1]['final_diameter_m']
    for x in rows:
        x['diameter_relative_delta_to_finest']=(x['final_diameter_m']-finest)/finest
        assert abs(x['diameter_relative_delta_to_finest'])<=criteria['refined_diameter_relative_delta_max']
    rejected=[]
    for temp in (CoolPropNH3.triple_temperature_K,240.0):
        try: run(temp,r['ambient_temperature_K'],r['pressure_Pa'],r['diameter_m'],.001,.001)
        except PhysicalScopeError as e: rejected.append({'liquid_temperature_K':temp,'status':str(e)})
        else: raise AssertionError('out-of-scope state accepted')
    return {'rows':rows,'fail_closed_bounds':rejected}
def main():
 p=argparse.ArgumentParser();p.add_argument('--case',required=True,choices=('all','property_consistency','dry_air_grid','refinement_bounds'));p.add_argument('--output',required=True,type=Path);a=p.parse_args()
 spec=json.loads(SPEC.read_text());criteria=spec['criteria'];work={'property_consistency':lambda:consistent(spec),'dry_air_grid':lambda:grid(spec,criteria),'refinement_bounds':lambda:refinement(spec,criteria)};names=list(work) if a.case=='all' else [a.case];start=time.perf_counter()
 payload={'status':'COOLPROP_NH3_DROPLET_PROPERTY_MATRIX_PASSED_NOT_SPRAY_FIELD_VALIDATED','requested_case':a.case,'results':{n:work[n]() for n in names},'fixture_sha256':digest(SPEC),'candidate_sha256':{str(x):digest(x) for x in (HERE/'nh3_droplet_coolprop.py',HERE/'run_actual_property_matrix.py',SPEC)},'elapsed_s':time.perf_counter()-start,'qualification':{'actual_NH3_saturation_property_consistency':True,'NH3_air_diffusivity_calibrated':False,'wet_air_condensation_or_fog':False,'spray_capture_rainout':False,'receptor_concentration_or_experiment':False}}
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(payload,indent=2,sort_keys=True)+'\n');print(payload['status'],a.output)
if __name__=='__main__':main()
