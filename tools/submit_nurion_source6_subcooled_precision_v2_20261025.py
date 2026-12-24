"""Freeze and submit independent source6 subcooled precision-v2 controls."""
from __future__ import annotations
import hashlib, io, json, re, subprocess, sys, tarfile
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
SOURCE=Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
OUT=ROOT/'outputs'/'nurion-source6-subcooled-precision-v2-20261025'
REMOTE='/scratch/r1021a02/ress_source6_subcooled_precision_v2_20261025'
PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python'
SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
def sha(b): return hashlib.sha256(b).hexdigest()

def design():
 sys.path[:0]=[str(SOURCE/'tools')]
 from conservative_flash_partition_20261025 import partition
 from check_conservative_flash_partition_20261025 import packet
 src=SOURCE/'results'/'ress_revision_20261024'/'dense_source_bins6_root_20261025'/'source_bins.npz'
 with np.load(src) as z:
  edges=z['edges_s']; bins=partition(packet(edges.tolist(),z['ammonia_mass_kg'].tolist(),z['stagnation_energy_J'].tolist()),pressure_Pa=101325.,liquid_capture_fraction=.5,remaining_kinetic_J_kg=0.)['bins']
 rows=[]
 # All bins use their paired source T/H; d and dry-air ratios are declared
 # numerical conditions, never inferred entrainment predictions.
 for i,b in enumerate(bins):
  if b['entrained_liquid_kg']<=0: continue
  h=b['entrained_liquid_enthalpy_J']/b['entrained_liquid_kg']
  if b['vapour_kg']!=0 or b['vapour_enthalpy_J']!=0: continue
  for d in (20e-6,200e-6,1e-3):
   for ratio in (20.,200.):
    for dt in (1e-3,2.5e-4,1.25e-4):
     rows.append({'index':len(rows),'source_bin':i,'generation_start_time_s':float(edges[i]),'generation_end_time_s':float(edges[i+1]),'liquid_temperature_K':b['temperature_K'],'liquid_specific_enthalpy_J_kg':h,'diameter_m':d,'dry_air_to_initial_liquid_mass_ratio':ratio,'gas_temperature_K':300.,'maximum_dt_s':dt})
 return rows,src

WORKER=r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE/'candidate'))
from finite_carrier_dry_nh3_air import FiniteCarrierDryNH3Drop
from finite_carrier_dry_nh3_air_precision_v2 import FiniteCarrierDryNH3DropPrecisionV2
from finite_carrier_entry_dispatch_v1 import FiniteCarrierEntry,dispatch_finite_carrier_entry
D=json.loads((HERE/'design.json').read_text());M=json.loads((HERE/'manifest.json').read_text())
for n in M['candidate']:assert hashlib.sha256((HERE/'candidate'/n).read_bytes()).hexdigest()==M['candidate'][n]
def run(i):
 o=dict(**i,calendar_time_s=(i['generation_start_time_s']+i['generation_end_time_s'])/2+.125,cohort_age_s=.125,interpolation_applied=False,forced_saturation_applied=False,saturated_model_substitution_applied=False,recipient_qualified=False,physical_validation=False,source_kind='generic_designed_source_not_measurement')
 try:
  # Derive only the declared carrier amount from the candidate's own droplet
  # mass; no ambient entrainment is predicted.
  s=FiniteCarrierDryNH3Drop(liquid_temperature_K=i['liquid_temperature_K'],diameter_m=i['diameter_m'],dry_air_mass_kg=1e-30,gas_temperature_K=i['gas_temperature_K'])
  ma=i['dry_air_to_initial_liquid_mass_ratio']*s.initial.liquid_mass_kg
  e=FiniteCarrierEntry(101325.,i['liquid_temperature_K'],i['liquid_specific_enthalpy_J_kg'],i['diameter_m'],ma,i['gas_temperature_K'])
  a=dispatch_finite_carrier_entry(e)
  if a['status']!='UNQUALIFIED_SUBCOOLED_DRY_ENTRY_ADMITTED':o.update(status='WITHHELD_ENTRY_DISPATCH',entry=a);return o
  m=FiniteCarrierDryNH3DropPrecisionV2(liquid_temperature_K=e.liquid_temperature_K,diameter_m=e.diameter_m,dry_air_mass_kg=e.dry_air_mass_kg,gas_temperature_K=e.carrier_gas_temperature_K)
  r=m.run(until_s=.125,maximum_dt_s=i['maximum_dt_s']);o.update(status=r['status'],reason=r.get('reason'),entry_status=a['status'],route=a['route'],source_subcooling_pressure_Pa=a['source_subcooling_pressure_Pa'],entry_liquid_enthalpy_residual_J_kg=a['liquid_enthalpy_residual_J_kg'],final=r.get('final'),total_enthalpy_residual_J=r.get('total_enthalpy_residual_J'),rejected_step_attempts=r.get('rejected_step_attempts'),step_count=len(r.get('rows',[])),initial_liquid_mass_kg=m.initial.liquid_mass_kg,initial_dry_air_mass_kg=ma)
  if r.get('final'):
   f=r['final'];o['nh3_mass_residual_kg']=m.initial.liquid_mass_kg-f['liquid_mass_kg']-f['vapour_nh3_mass_kg'];o['dry_air_mass_residual_kg']=ma-f['dry_air_mass_kg'];o['final_clock_exact']=abs(f['time_s']-.125)<=1e-9
 except Exception as e:o.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(e),traceback=traceback.format_exc())
 (HERE/f'case_{i["index"]:05d}.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');return o
if __name__=='__main__':
 shard,count=int(sys.argv[1]),int(sys.argv[2]);rows=[x for x in D['cases'] if x['index']%count==shard]
 with ProcessPoolExecutor(max_workers=32) as ex:out=[f.result() for f in as_completed([ex.submit(run,x) for x in rows])]
 (HERE/f'terminal_{shard:02d}.json').write_text(json.dumps({'shard':shard,'records':len(out)},indent=2)+'\n')
'''
def job(shard,count): return f'''#!/bin/bash
#PBS -N scp2_{shard}
#PBS -q normal
#PBS -A inhouse
#PBS -l select=1:ncpus=64:mpiprocs=1:ompthreads=1
#PBS -l walltime=12:00:00
#PBS -o {REMOTE}/pbs_{shard}.out
#PBS -e {REMOTE}/pbs_{shard}.err
set -euo pipefail
cd {REMOTE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PYTHON} -B worker.py {shard} {count}
'''.encode()
def main():
 rows,src=design();base=ROOT/'candidates'/'nh3_finite_carrier_cohort_20261025';count=24
 names=('finite_carrier_dry_nh3_air.py','finite_carrier_dry_nh3_air_precision_v2.py','finite_carrier_entry_dispatch_v1.py','saturated_entry_finite_carrier_reference.py')
 files={'candidate/'+n:(base/n).read_bytes() for n in names};files['worker.py']=WORKER.encode();files['design.json']=json.dumps({'cases':rows,'source_bins_sha256':sha(src.read_bytes()),'scope':'Generic designed source6 paired subcooled T/H; declared finite dry-air ratios and diameters; precision-v2 numerical controls. No primary vapour, phase substitution, entrainment prediction, source scaling, recipient, geometry, wet chemistry, field or physical validation.'},indent=2).encode()
 for k in range(count):files[f'job_{k}.pbs']=job(k,count)
 files['manifest.json']=json.dumps({'candidate':{n:sha(files['candidate/'+n]) for n in names},'files':{n:sha(v) for n,v in files.items()}},indent=2).encode()
 if OUT.exists():raise RuntimeError('immutable local snapshot exists; refusing to replace')
 OUT.mkdir(parents=True)
 for n in ('design.json','worker.py','manifest.json'):(OUT/n).write_bytes(files[n])
 b=io.BytesIO()
 with tarfile.open(fileobj=b,mode='w:gz') as a:
  for n,v in files.items():q=tarfile.TarInfo(n);q.size=len(v);a.addfile(q,io.BytesIO(v))
 d=subprocess.run(SSH+[f'mkdir -p {REMOTE} && tar -xzf - -C {REMOTE}'],input=b.getvalue(),capture_output=True,timeout=120)
 if d.returncode:raise RuntimeError(d.stderr.decode(errors='replace'))
 jobs=[]
 for k in range(count):
  q=subprocess.run(SSH+[f'bash -n {REMOTE}/job_{k}.pbs && cd {REMOTE} && qsub job_{k}.pbs'],capture_output=True,timeout=120)
  if q.returncode:raise RuntimeError(q.stderr.decode(errors='replace'))
  m=re.findall(rb'\b\d+\.pbs\b',q.stdout)
  if not m:raise RuntimeError(repr(q.stdout))
  jobs.append({'shard':k,'job_id':m[-1].decode()})
 audit={'remote':REMOTE,'jobs':jobs,'conditions':len(rows),'physical_settings':'1177 paired adaptive source bins x 3 declared diameters x 2 dry-air ratios; source adaptive bins are not independent experiments','time_controls':[1e-3,2.5e-4,1.25e-4],'requested_cores':count*64,'source_bins_sha256':sha(src.read_bytes()),'manifest_sha256':sha(files['manifest.json']),'immutable_snapshot':True,'recovery':'copy case_*.json and terminal_*.json from remote after PBS completion; do not rerun existing jobs'}
 (OUT/'submission.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
