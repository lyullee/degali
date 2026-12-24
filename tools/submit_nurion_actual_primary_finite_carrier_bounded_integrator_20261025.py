"""Freeze and submit bounded-integrator controls without altering prior matrices."""
from __future__ import annotations
import hashlib, importlib.util, io, json, re, subprocess, tarfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-bounded-integrator-20261025'
REMOTE='/scratch/r1021a02/ress_actual_primary_finite_carrier_bounded_integrator_20261025'
PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python'
SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
def sha(b:bytes)->str:return hashlib.sha256(b).hexdigest()

def cases():
 p=ROOT/'tools'/'submit_nurion_actual_primary_finite_carrier_similarity_20261025.py';s=importlib.util.spec_from_file_location('actual_source',p);assert s and s.loader;m=importlib.util.module_from_spec(s);s.loader.exec_module(m);states,hashes=m.source_states();rows=[]
 for state in states:
  for ratio in (20.,200.):
   for d in (20e-6,200e-6,1e-3):
    for eps in (1e-4,1e-6):
     horizon=20.*(d/200e-6)**2
     rows.append({'index':len(rows),**state,'control_type':'bounded_dop853_tail','air_to_initial_liquid_mass_ratio':ratio,'diameter_m':d,'tail_liquid_fraction':eps,'until_s':horizon,'dimensionless_horizon_s_m2':horizon/d**2,'expected_he_phase_branch':'ALL_GAS_HE','pressure_Pa':101325.,'air_reference_temperature_K':300.,'rtol':2.5e-9,'initial_max_fraction_step':1e-2,'minimum_max_fraction_step':5e-8,'retry_limit':6,'rhs_evaluation_budget':250000,'mass_transfer_multiplier':1.,'heat_transfer_multiplier':1.})
   rows.append({'index':len(rows),**state,'control_type':'radau_log_independent_control','air_to_initial_liquid_mass_ratio':ratio,'diameter_m':200e-6,'tail_liquid_fraction':1e-6,'until_s':20.,'dimensionless_horizon_s_m2':20./(200e-6)**2,'expected_he_phase_branch':'ALL_GAS_HE','pressure_Pa':101325.,'air_reference_temperature_K':300.,'rtol':2.5e-9,'initial_max_fraction_step':5e-4,'minimum_max_fraction_step':None,'retry_limit':None,'rhs_evaluation_budget':None,'mass_transfer_multiplier':1.,'heat_transfer_multiplier':1.})
 return rows,hashes

WORKER=r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE/'candidate'))
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference,SaturatedEntryScopeError
from bounded_trust_domain_integrator import run_bounded_dop853,run_radau_log_temperature_control
DESIGN=json.loads((HERE/'design.json').read_text());MANIFEST=json.loads((HERE/'manifest.json').read_text())
for n in ('saturated_entry_finite_carrier_reference.py','bounded_trust_domain_integrator.py'):assert hashlib.sha256((HERE/'candidate'/n).read_bytes()).hexdigest()==MANIFEST['candidate/'+n]
def build(i):
 s=SaturatedEntryFiniteCarrierReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=1e-12,gas_temperature_K=i['air_reference_temperature_K']);m0=s.initial_liquid_mass_kg;ma=i['air_to_initial_liquid_mass_ratio']*m0;mg=i['primary_to_entrained_liquid_mass_ratio']*m0
 return SaturatedEntryFiniteCarrierReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=ma,gas_temperature_K=i['air_reference_temperature_K'],initial_primary_vapour_nh3_mass_kg=mg,initial_primary_vapour_enthalpy_J=mg*i['primary_vapour_specific_enthalpy_J_kg'],mass_transfer_multiplier=i['mass_transfer_multiplier'],heat_transfer_multiplier=i['heat_transfer_multiplier']),m0,ma,mg
def run(i):
 o=dict(**i,explicit_air_mass_ratio_condition=True,carrier_air_mass_predicted=False,water_mass_kg=0.,physical_validation=False,recipient_qualified=False,source_primary_vapour_preserved=True,source_captured_liquid_excluded=True,nominal_transfer_multipliers=True,temperature_nudge_applied=False,temperature_clip_applied=False)
 try:
  m,m0,ma,mg=build(i);phase=m.homogeneous_equilibrium_phase_branch();o.update(he_phase_branch=phase['phase_branch'],he_phase_detail=phase,initial_liquid_mass_kg=m0,initial_dry_air_mass_kg=ma,initial_primary_vapour_mass_kg=mg,initial_mass_ratios={'air_over_liquid':ma/m0,'primary_over_liquid':mg/m0},initial_gas_enthalpy_root_residual_J=m.initial_gas_enthalpy_root_residual_J)
  if phase['phase_branch']!=i['expected_he_phase_branch']:raise AssertionError('unexpected HE phase branch')
  if i['control_type']=='bounded_dop853_tail':r=run_bounded_dop853(m,until_s=i['until_s'],rtol=i['rtol'],initial_max_fraction_step=i['initial_max_fraction_step'],minimum_max_fraction_step=i['minimum_max_fraction_step'],retry_limit=i['retry_limit'],rhs_evaluation_budget=i['rhs_evaluation_budget'],tail_liquid_fraction=i['tail_liquid_fraction'])
  else:
   c=run_radau_log_temperature_control(m,target_released_fraction=1.-i['tail_liquid_fraction'],rtol=i['rtol'],max_fraction_step=i['initial_max_fraction_step']);f=c['final'];tail=m._finite_extinction_tail(1.-i['tail_liquid_fraction'],[f['liquid_temperature_K'],f['time_s'],f['gas_temperature_K']]) if c['exception'] is None else None
   r={'status':c['status'],'terminal_reason':c['exception'] or 'RADAU_LOG_CONTROL_REACHED_TAIL_START','initial':c['accepted_states'][0],'final':f,'tail':tail,'accepted_states':c['accepted_states'],'last_trial_records':c['last_trial_records'],'total_rhs_evaluations':None,'rollback_total':None,'total_enthalpy_residual_J':None if tail is None else tail['total_enthalpy_residual_J']}
  o.update(status=r['status'],terminal_reason=r['terminal_reason'],initial=r.get('initial'),final=r.get('final'),tail=r.get('tail'),total_enthalpy_residual_J=r.get('total_enthalpy_residual_J'),total_enthalpy_residual_normalized=r.get('total_enthalpy_residual_normalized'),accepted_states=r.get('accepted_states'),attempt_log=r.get('attempt_log'),last_trial_records=r.get('last_trial_records'),total_rhs_evaluations=r.get('total_rhs_evaluations'),rollback_total=r.get('rollback_total'))
  o['invariants_pass']=bool(r.get('tail')) and abs(r.get('total_enthalpy_residual_J',float('inf')))<=1e-8 and not o['temperature_nudge_applied'] and not o['temperature_clip_applied']
 except SaturatedEntryScopeError as e:o.update(status='WITHHELD_FINITE_CARRIER_SCOPE',terminal_reason=str(e),invariants_pass=False)
 except Exception as e:o.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(e),traceback=traceback.format_exc(),invariants_pass=False)
 (HERE/f'case_{i["index"]:04d}.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');return o
if __name__=='__main__':
 shard,count=int(sys.argv[1]),int(sys.argv[2]);selected=[r for r in DESIGN['cases'] if r['index']%count==shard]
 with ProcessPoolExecutor(max_workers=32) as ex:rows=[f.result() for f in as_completed([ex.submit(run,r) for r in selected])]
 (HERE/f'terminal_{shard:02d}.json').write_text(json.dumps({'shard':shard,'rows':rows},indent=2,allow_nan=False)+'\n')
'''
def job(shard,count):return f'''#!/bin/bash
#PBS -N fcbd_{shard}
#PBS -q normal
#PBS -A inhouse
#PBS -l select=1:ncpus=64:mpiprocs=1:ompthreads=1
#PBS -l walltime=04:00:00
#PBS -o {REMOTE}/pbs_{shard}.out
#PBS -e {REMOTE}/pbs_{shard}.err
set -euo pipefail
cd {REMOTE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PYTHON} -B worker.py {shard} {count}
'''.encode()
def main():
 rows,hashes=cases();base=ROOT/'candidates'/'nh3_finite_carrier_cohort_20261025';count=6
 scope='Frozen bounded-DOP853 numerical candidate with accepted-state rollback and independent Radau/log-temperature control. Actual source ratios 20 and 200 only; nominal multipliers; long tail horizons separate from the 600 s risk window. No clipping, nudging, field validation, mixture EOS/VLE, condensation closure, or recipient handoff.'
 design={'cases':rows,'source_sha256':hashes,'scope':scope};files={'candidate/saturated_entry_finite_carrier_reference.py':(base/'saturated_entry_finite_carrier_reference.py').read_bytes(),'candidate/bounded_trust_domain_integrator.py':(base/'bounded_trust_domain_integrator.py').read_bytes(),'worker.py':WORKER.encode(),'design.json':json.dumps(design,indent=2).encode()}
 for k in range(count):files[f'job_{k}.pbs']=job(k,count)
 files['manifest.json']=json.dumps({n:sha(v) for n,v in files.items()},indent=2).encode()
 if OUT.exists():
  if any(not(OUT/n).exists() or (OUT/n).read_bytes()!=files[n] for n in ('design.json','worker.py','manifest.json')):raise RuntimeError('existing local snapshot differs; refusing to resume')
 else:
  OUT.mkdir(parents=True)
  for n in ('design.json','worker.py','manifest.json'):(OUT/n).write_bytes(files[n])
 b=io.BytesIO()
 with tarfile.open(fileobj=b,mode='w:gz') as a:
  for n,v in files.items():q=tarfile.TarInfo(n);q.size=len(v);a.addfile(q,io.BytesIO(v))
 d=subprocess.run(SSH+[f'mkdir -p {REMOTE} && tar -xzf - -C {REMOTE}'],input=b.getvalue(),capture_output=True,timeout=120)
 if d.returncode:raise RuntimeError(d.stderr.decode(errors='replace'))
 submitted=json.loads((OUT/'submission.json').read_text())['jobs'] if(OUT/'submission.json').exists() else [];known={x['shard'] for x in submitted}
 for k in range(count):
  if k in known:continue
  r=subprocess.run(SSH+[f'bash -n {REMOTE}/job_{k}.pbs && cd {REMOTE} && qsub job_{k}.pbs'],capture_output=True,timeout=120)
  if r.returncode:raise RuntimeError(r.stderr.decode(errors='replace'))
  found=re.findall(rb'\b\d+\.pbs\b',r.stdout)
  if not found:raise RuntimeError(f'unrecognised qsub output {r.stdout!r}')
  submitted.append({'shard':k,'job_id':found[-1].decode()})
 audit={'remote':REMOTE,'jobs':submitted,'conditions':len(rows),'requested_cores':count*64,'candidate_sha256':{n:sha(files['candidate/'+n]) for n in ('saturated_entry_finite_carrier_reference.py','bounded_trust_domain_integrator.py')},'source_sha256':hashes,'immutable_snapshot':True,'scope':scope};(OUT/'submission.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
