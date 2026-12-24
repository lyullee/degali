"""Independent ULP-endpoint Radau control; prior matrices remain immutable."""
from __future__ import annotations
import hashlib,importlib.util,io,json,re,subprocess,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-endpoint-ulp-radau-20261025';REMOTE='/scratch/r1021a02/ress_actual_primary_finite_carrier_endpoint_ulp_radau_20261025';PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python';SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
def sha(b):return hashlib.sha256(b).hexdigest()
def cases():
 p=ROOT/'tools'/'submit_nurion_actual_primary_finite_carrier_similarity_20261025.py';s=importlib.util.spec_from_file_location('src',p);assert s and s.loader;m=importlib.util.module_from_spec(s);s.loader.exec_module(m);states,h=m.source_states();rows=[]
 for st in states:
  for ratio in (20.,200.):rows.append({'index':len(rows),**st,'air_to_initial_liquid_mass_ratio':ratio,'diameter_m':200e-6,'tail_liquid_fraction':1e-6,'pressure_Pa':101325.,'air_reference_temperature_K':300.,'rtol':2.5e-9,'expected_he_phase_branch':'ALL_GAS_HE'})
 return rows,h
WORKER=r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE/'candidate'))
from saturated_entry_finite_carrier_endpoint_ulp_v3 import EndpointUlpSaturatedEntryReference
from bounded_radau_log_control_v2 import run_bounded_radau_log_temperature_control
from saturated_entry_finite_carrier_reference import SaturatedEntryScopeError
D=json.loads((HERE/'design.json').read_text());M=json.loads((HERE/'manifest.json').read_text())
for n in ('saturated_entry_finite_carrier_reference.py','bounded_trust_domain_integrator.py','bounded_radau_log_control_v2.py','saturated_entry_finite_carrier_endpoint_ulp_v3.py'):assert hashlib.sha256((HERE/'candidate'/n).read_bytes()).hexdigest()==M['candidate/'+n]
def run(i):
 o=dict(**i,physical_validation=False,recipient_qualified=False,carrier_air_mass_predicted=False,temperature_nudge_applied=False,temperature_clip_applied=False,endpoint_classification_only=True)
 try:
  s=EndpointUlpSaturatedEntryReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=1e-12,gas_temperature_K=i['air_reference_temperature_K']);m0=s.initial_liquid_mass_kg;ma=i['air_to_initial_liquid_mass_ratio']*m0;mg=i['primary_to_entrained_liquid_mass_ratio']*m0;m=EndpointUlpSaturatedEntryReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=ma,gas_temperature_K=i['air_reference_temperature_K'],initial_primary_vapour_nh3_mass_kg=mg,initial_primary_vapour_enthalpy_J=mg*i['primary_vapour_specific_enthalpy_J_kg']);p=m.homogeneous_equilibrium_phase_branch();o.update(he_phase_branch=p['phase_branch'],initial_liquid_mass_kg=m0,initial_dry_air_mass_kg=ma,initial_primary_vapour_mass_kg=mg)
  if p['phase_branch']!=i['expected_he_phase_branch']:raise AssertionError('unexpected HE branch')
  c=run_bounded_radau_log_temperature_control(m,target_released_fraction=1-i['tail_liquid_fraction'],rtol=i['rtol']);f=c['final'];tail=m._finite_extinction_tail(1-i['tail_liquid_fraction'],[f['liquid_temperature_K'],f['time_s'],f['gas_temperature_K']]) if c['exception'] is None else None;o.update(status=c['status'],terminal_reason=c['exception'] or 'RADAU_ULP_REACHED_TAIL_START',final=f,tail=tail,accepted_states=c['accepted_states'],attempt_log=c['attempt_log'],last_trial_records=c['last_trial_records'],total_rhs_evaluations=c['total_rhs_evaluations'],rollback_total=c['rollback_total'],total_enthalpy_residual_J=None if tail is None else tail['total_enthalpy_residual_J']);o['invariants_pass']=tail is not None and abs(tail['total_enthalpy_residual_J'])<=1e-8
 except SaturatedEntryScopeError as e:o.update(status='WITHHELD_FINITE_CARRIER_SCOPE',terminal_reason=str(e),invariants_pass=False)
 except Exception as e:o.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(e),traceback=traceback.format_exc(),invariants_pass=False)
 (HERE/f'case_{i["index"]:04d}.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');return o
if __name__=='__main__':
 k,n=int(sys.argv[1]),int(sys.argv[2]);xs=[r for r in D['cases'] if r['index']%n==k]
 with ProcessPoolExecutor(max_workers=32) as ex:rows=[f.result() for f in as_completed([ex.submit(run,r) for r in xs])]
 (HERE/f'terminal_{k:02d}.json').write_text(json.dumps({'shard':k,'rows':rows},indent=2,allow_nan=False)+'\n')
'''
def job(k,n):return f'''#!/bin/bash
#PBS -N fculp_{k}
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
 rows,h=cases();base=ROOT/'candidates'/'nh3_finite_carrier_cohort_20261025';n=3;scope='Independent actual-source Radau control with ULP-stable exact-saturation endpoint classification only. No state nudge/clip, no altered transfer law, no validation or recipient qualification.';names=('saturated_entry_finite_carrier_reference.py','bounded_trust_domain_integrator.py','bounded_radau_log_control_v2.py','saturated_entry_finite_carrier_endpoint_ulp_v3.py');design={'cases':rows,'source_sha256':h,'scope':scope};files={'candidate/'+x:(base/x).read_bytes() for x in names};files.update({'worker.py':WORKER.encode(),'design.json':json.dumps(design,indent=2).encode()})
 for k in range(n):files[f'job_{k}.pbs']=job(k,n)
 files['manifest.json']=json.dumps({k:sha(v) for k,v in files.items()},indent=2).encode()
 if OUT.exists():
  if any(not(OUT/k).exists() or (OUT/k).read_bytes()!=files[k] for k in ('design.json','worker.py','manifest.json')):raise RuntimeError('existing snapshot differs; refusing resume')
 else:
  OUT.mkdir(parents=True)
  for k in ('design.json','worker.py','manifest.json'):(OUT/k).write_bytes(files[k])
 b=io.BytesIO()
 with tarfile.open(fileobj=b,mode='w:gz') as a:
  for k,v in files.items():q=tarfile.TarInfo(k);q.size=len(v);a.addfile(q,io.BytesIO(v))
 r=subprocess.run(SSH+[f'mkdir -p {REMOTE} && tar -xzf - -C {REMOTE}'],input=b.getvalue(),capture_output=True,timeout=120)
 if r.returncode:raise RuntimeError(r.stderr.decode(errors='replace'))
 js=json.loads((OUT/'submission.json').read_text())['jobs'] if(OUT/'submission.json').exists() else[];known={x['shard'] for x in js}
 for k in range(n):
  if k in known:continue
  r=subprocess.run(SSH+[f'bash -n {REMOTE}/job_{k}.pbs && cd {REMOTE} && qsub job_{k}.pbs'],capture_output=True,timeout=120)
  if r.returncode:raise RuntimeError(r.stderr.decode(errors='replace'))
  f=re.findall(rb'\b\d+\.pbs\b',r.stdout)
  if not f:raise RuntimeError(f'unrecognised qsub output {r.stdout!r}')
  js.append({'shard':k,'job_id':f[-1].decode()})
 a={'remote':REMOTE,'jobs':js,'conditions':len(rows),'requested_cores':n*64,'candidate_sha256':{x:sha(files['candidate/'+x]) for x in names},'source_sha256':h,'immutable_snapshot':True,'scope':scope};(OUT/'submission.json').write_text(json.dumps(a,indent=2)+'\n');print(json.dumps(a,indent=2))
if __name__=='__main__':main()
