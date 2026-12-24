"""Parallel classification of v1 Radau failure and sparse-air physical-scope conditions."""
from __future__ import annotations
import hashlib,importlib.util,io,json,re,subprocess,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-failure-classification-20261025';REMOTE='/scratch/r1021a02/ress_actual_primary_finite_carrier_failure_classification_20261025';PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python';SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
def sha(b):return hashlib.sha256(b).hexdigest()
def cases():
 p=ROOT/'tools'/'submit_nurion_actual_primary_finite_carrier_similarity_20261025.py';s=importlib.util.spec_from_file_location('src',p);assert s and s.loader;m=importlib.util.module_from_spec(s);s.loader.exec_module(m);states,h=m.source_states();rows=[]
 for state in states:
  for ratio in (20.,200.):rows.append({'index':len(rows),**state,'control_type':'radau_v2_all_gas_control','air_to_initial_liquid_mass_ratio':ratio,'expected_he_phase_branch':'ALL_GAS_HE','diameter_m':200e-6,'tail_liquid_fraction':1e-6,'until_s':20.,'pressure_Pa':101325.,'air_reference_temperature_K':300.,'rtol':2.5e-9})
  for ratio in (.2,2.):rows.append({'index':len(rows),**state,'control_type':'sparse_air_phase_scope_screen','air_to_initial_liquid_mass_ratio':ratio,'expected_he_phase_branch':'LIQUID_RETAINING_HE','diameter_m':200e-6,'tail_liquid_fraction':1e-6,'until_s':20.,'pressure_Pa':101325.,'air_reference_temperature_K':300.,'rtol':2.5e-9})
 return rows,h
WORKER=r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE/'candidate'))
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference,SaturatedEntryScopeError
from bounded_trust_domain_integrator import run_bounded_dop853
from bounded_radau_log_control_v2 import run_bounded_radau_log_temperature_control
D=json.loads((HERE/'design.json').read_text());M=json.loads((HERE/'manifest.json').read_text())
for n in ('saturated_entry_finite_carrier_reference.py','bounded_trust_domain_integrator.py','bounded_radau_log_control_v2.py'):assert hashlib.sha256((HERE/'candidate'/n).read_bytes()).hexdigest()==M['candidate/'+n]
def build(i):
 s=SaturatedEntryFiniteCarrierReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=1e-12,gas_temperature_K=i['air_reference_temperature_K']);m0=s.initial_liquid_mass_kg;ma=i['air_to_initial_liquid_mass_ratio']*m0;mg=i['primary_to_entrained_liquid_mass_ratio']*m0
 return SaturatedEntryFiniteCarrierReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=ma,gas_temperature_K=i['air_reference_temperature_K'],initial_primary_vapour_nh3_mass_kg=mg,initial_primary_vapour_enthalpy_J=mg*i['primary_vapour_specific_enthalpy_J_kg']),m0,ma,mg
def run(i):
 o=dict(**i,physical_validation=False,recipient_qualified=False,carrier_air_mass_predicted=False,temperature_nudge_applied=False,temperature_clip_applied=False,nominal_transfer_multipliers=True)
 try:
  m,m0,ma,mg=build(i);p=m.homogeneous_equilibrium_phase_branch();o.update(he_phase_branch=p['phase_branch'],he_phase_detail=p,initial_liquid_mass_kg=m0,initial_dry_air_mass_kg=ma,initial_primary_vapour_mass_kg=mg)
  if p['phase_branch']!=i['expected_he_phase_branch']:raise AssertionError('unexpected HE phase branch')
  if i['control_type']=='radau_v2_all_gas_control':
   c=run_bounded_radau_log_temperature_control(m,target_released_fraction=1-i['tail_liquid_fraction'],rtol=i['rtol']);f=c['final'];tail=m._finite_extinction_tail(1-i['tail_liquid_fraction'],[f['liquid_temperature_K'],f['time_s'],f['gas_temperature_K']]) if c['exception'] is None else None;o.update(status=c['status'],terminal_reason=c['exception'] or 'RADAU_V2_REACHED_TAIL_START',final=f,tail=tail,accepted_states=c['accepted_states'],attempt_log=c['attempt_log'],last_trial_records=c['last_trial_records'],total_rhs_evaluations=c['total_rhs_evaluations'],rollback_total=c['rollback_total'],total_enthalpy_residual_J=None if tail is None else tail['total_enthalpy_residual_J']);o['invariants_pass']=tail is not None and abs(tail['total_enthalpy_residual_J'])<=1e-8
  else:
   r=run_bounded_dop853(m,until_s=i['until_s'],rtol=i['rtol'],initial_max_fraction_step=1e-2,minimum_max_fraction_step=5e-8,retry_limit=6,rhs_evaluation_budget=250000,tail_liquid_fraction=i['tail_liquid_fraction']);o.update(status=r['status'],terminal_reason=r['terminal_reason'],final=r.get('final'),tail=r.get('tail'),accepted_states=r.get('accepted_states'),attempt_log=r.get('attempt_log'),last_trial_records=r.get('last_trial_records'),total_rhs_evaluations=r.get('total_rhs_evaluations'),rollback_total=r.get('rollback_total'),total_enthalpy_residual_J=r.get('total_enthalpy_residual_J'));o['invariants_pass']=not r['status'].startswith('NUMERICAL_FAILURE')
 except SaturatedEntryScopeError as e:o.update(status='WITHHELD_FINITE_CARRIER_SCOPE',terminal_reason=str(e),invariants_pass=False)
 except Exception as e:o.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(e),traceback=traceback.format_exc(),invariants_pass=False)
 (HERE/f'case_{i["index"]:04d}.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');return o
if __name__=='__main__':
 shard,count=int(sys.argv[1]),int(sys.argv[2]);xs=[r for r in D['cases'] if r['index']%count==shard]
 with ProcessPoolExecutor(max_workers=32) as ex:rows=[f.result() for f in as_completed([ex.submit(run,r) for r in xs])]
 (HERE/f'terminal_{shard:02d}.json').write_text(json.dumps({'shard':shard,'rows':rows},indent=2,allow_nan=False)+'\n')
'''
def job(k,n):return f'''#!/bin/bash
#PBS -N fccls_{k}
#PBS -q normal
#PBS -A inhouse
#PBS -l select=1:ncpus=64:mpiprocs=1:ompthreads=1
#PBS -l walltime=04:00:00
#PBS -o {REMOTE}/pbs_{k}.out
#PBS -e {REMOTE}/pbs_{k}.err
set -euo pipefail
cd {REMOTE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PYTHON} -B worker.py {k} {n}
'''.encode()
def main():
 rows,h=cases();base=ROOT/'candidates'/'nh3_finite_carrier_cohort_20261025';n=3;scope='Independent v2 Radau failure-repair controls for all-gas actual source ratios20/200 plus bounded-DOP853 sparse-air .2/2 phase-scope classification. Prior campaigns untouched; no physical validation or 600s completion claim.';design={'cases':rows,'source_sha256':h,'scope':scope};files={'candidate/saturated_entry_finite_carrier_reference.py':(base/'saturated_entry_finite_carrier_reference.py').read_bytes(),'candidate/bounded_trust_domain_integrator.py':(base/'bounded_trust_domain_integrator.py').read_bytes(),'candidate/bounded_radau_log_control_v2.py':(base/'bounded_radau_log_control_v2.py').read_bytes(),'worker.py':WORKER.encode(),'design.json':json.dumps(design,indent=2).encode()}
 for k in range(n):files[f'job_{k}.pbs']=job(k,n)
 files['manifest.json']=json.dumps({k:sha(v) for k,v in files.items()},indent=2).encode()
 if OUT.exists():
  if any(not(OUT/k).exists() or (OUT/k).read_bytes()!=files[k] for k in ('design.json','worker.py','manifest.json')):raise RuntimeError('existing snapshot differs; refusing resume')
 else:
  OUT.mkdir(parents=True)
  for k in ('design.json','worker.py','manifest.json'):(OUT/k).write_bytes(files[k])
 b=io.BytesIO()
 with tarfile.open(fileobj=b,mode='w:gz') as a:
  for k,v in files.items():i=tarfile.TarInfo(k);i.size=len(v);a.addfile(i,io.BytesIO(v))
 q=subprocess.run(SSH+[f'mkdir -p {REMOTE} && tar -xzf - -C {REMOTE}'],input=b.getvalue(),capture_output=True,timeout=120)
 if q.returncode:raise RuntimeError(q.stderr.decode(errors='replace'))
 js=json.loads((OUT/'submission.json').read_text())['jobs'] if(OUT/'submission.json').exists() else [];known={v['shard'] for v in js}
 for k in range(n):
  if k in known:continue
  q=subprocess.run(SSH+[f'bash -n {REMOTE}/job_{k}.pbs && cd {REMOTE} && qsub job_{k}.pbs'],capture_output=True,timeout=120)
  if q.returncode:raise RuntimeError(q.stderr.decode(errors='replace'))
  f=re.findall(rb'\b\d+\.pbs\b',q.stdout)
  if not f:raise RuntimeError(f'unrecognised qsub output {q.stdout!r}')
  js.append({'shard':k,'job_id':f[-1].decode()})
 a={'remote':REMOTE,'jobs':js,'conditions':len(rows),'requested_cores':n*64,'candidate_sha256':{x:sha(files['candidate/'+x]) for x in ('saturated_entry_finite_carrier_reference.py','bounded_trust_domain_integrator.py','bounded_radau_log_control_v2.py')},'source_sha256':h,'immutable_snapshot':True,'scope':scope};(OUT/'submission.json').write_text(json.dumps(a,indent=2)+'\n');print(json.dumps(a,indent=2))
if __name__=='__main__':main()
