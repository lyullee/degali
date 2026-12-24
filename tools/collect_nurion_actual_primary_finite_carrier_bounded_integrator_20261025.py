"""Read-only recovery/audit for frozen bounded-integrator actual-source controls."""
from __future__ import annotations
from collections import Counter, defaultdict
import hashlib, io, json, subprocess, sys, tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-bounded-integrator-20261025'
REMOTE='/scratch/r1021a02/ress_actual_primary_finite_carrier_bounded_integrator_20261025'
PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python'
SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
def main():
 tag=sys.argv[1]
 if not tag.isalnum():raise ValueError('tag must be alphanumeric')
 out=BASE/f'snapshot_{tag}';out.mkdir()
 code=f'''from pathlib import Path
import sys,tarfile
p=Path({REMOTE!r})
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as a:
 for f in sorted(list(p.glob('case_*.json'))+list(p.glob('terminal_*.json'))+list(p.glob('pbs_*.out'))+list(p.glob('pbs_*.err'))+[p/'design.json',p/'manifest.json']):
  if f.exists():a.add(f,arcname=f.name,recursive=False)
'''
 f=subprocess.run(SSH+[f'{PYTHON} -'],input=code.encode(),capture_output=True,timeout=240)
 if f.returncode:raise RuntimeError(f.stderr.decode(errors='replace'))
 raw=f.stdout;(out/'snapshot.tar.gz').write_bytes(raw)
 with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as a:a.extractall(out,filter='data')
 design=json.loads((BASE/'design.json').read_text())
 if json.loads((BASE/'manifest.json').read_text())!=json.loads((out/'manifest.json').read_text()):raise AssertionError('remote manifest mismatch')
 expected={x['index']:x for x in design['cases']};rows=[]
 for p in sorted(out.glob('case_*.json')):
  row=json.loads(p.read_text());original=expected.get(row['index'])
  if original is None or any(row.get(k)!=v for k,v in original.items()):raise AssertionError(f'design mismatch {p.name}')
  rows.append(row)
 if len(rows)!=len(expected) or {r['index'] for r in rows}!=set(expected):raise AssertionError(f'incomplete recovery {len(rows)}/{len(expected)}')
 bounded=[r for r in rows if r['control_type']=='bounded_dop853_tail'];radau=[r for r in rows if r['control_type']=='radau_log_independent_control']
 invariant_fail=[r['index'] for r in rows if not r.get('invariants_pass')]
 missing_metadata=[r['index'] for r in bounded if not r.get('accepted_states') or r.get('attempt_log') is None or r.get('rollback_total') is None]
 groups=defaultdict(list)
 for r in bounded:groups[(r['source_family'],r['source_pipe_diameter_mm'],r['source_bin'],r['air_to_initial_liquid_mass_ratio'],r['tail_liquid_fraction'])].append(r)
 sim=[]
 for key,g in groups.items():
  if len(g)!=3:sim.append({'group':key,'reason':'missing diameter'});continue
  v=[r['tail']['liquid_extinction_time_s']/r['diameter_m']**2 for r in g]
  # t/d^2 is O(10^8 s m^-2 here); an absolute 1e-3 criterion would turn
  # floating-point-scale differences into false failures.  This remains a
  # candidate-internal numerical similarity check, so use a declared relative
  # tolerance rather than presenting an arbitrary absolute physical scale.
  if (max(v)-min(v))/max(abs(max(v)),1.)>1e-7:sim.append({'group':key,'reason':'scaled extinction-time relative spread','relative_spread':(max(v)-min(v))/max(abs(max(v)),1.),'spread_s_m2':max(v)-min(v)})
 refine=defaultdict(list)
 for r in bounded:refine[(r['source_family'],r['source_pipe_diameter_mm'],r['source_bin'],r['air_to_initial_liquid_mass_ratio'],r['diameter_m'])].append(r)
 threshold=[]
 for key,g in refine.items():
  if len(g)!=2:threshold.append({'group':key,'reason':'missing threshold'});continue
  v=[r['tail']['liquid_extinction_time_s'] for r in g]
  if max(v)-min(v)>1e-3*max(v):threshold.append({'group':key,'reason':'tail-threshold sensitivity','spread_s':max(v)-min(v)})
 lookup={(r['source_family'],r['source_pipe_diameter_mm'],r['source_bin'],r['air_to_initial_liquid_mass_ratio']):r for r in radau};independent=[]
 for r in bounded:
  if r['diameter_m']!=200e-6 or r['tail_liquid_fraction']!=1e-6:continue
  q=lookup.get((r['source_family'],r['source_pipe_diameter_mm'],r['source_bin'],r['air_to_initial_liquid_mass_ratio']))
  if not q:independent.append({'index':r['index'],'reason':'missing radau counterpart'});continue
  if q.get('tail') is None:
   independent.append({'index':r['index'],'reason':'radau counterpart withheld','status':q.get('status'),'terminal_reason':q.get('terminal_reason')});continue
  a,b=r['tail']['liquid_extinction_time_s'],q['tail']['liquid_extinction_time_s']
  if abs(a-b)>1e-5*max(a,b):independent.append({'index':r['index'],'reason':'bounded-radau extinction mismatch','relative_difference':abs(a-b)/max(a,b)})
 ratio200_rollbacks=[r['index'] for r in bounded if r['air_to_initial_liquid_mass_ratio']==200. and r.get('rollback_total',0)>0]
 audit={'status':'RECOVERED_AND_BOUNDED_COMPONENT_AUDITED_NOT_PHYSICALLY_VALIDATED','expected_conditions':len(expected),'recovered_conditions':len(rows),'status_counts':dict(Counter(r['status'] for r in rows)),'invariant_failures':invariant_fail,'missing_accepted_or_trial_metadata':missing_metadata,'diameter_similarity_failures':sim,'tail_threshold_failures':threshold,'independent_radau_comparison_failures':independent,'ratio200_cases_with_actual_rollback':ratio200_rollbacks,'max_abs_enthalpy_residual_J':max(abs(r.get('total_enthalpy_residual_J') or 0.) for r in rows),'remote_manifest_matches_submission':True,'nonempty_stderr_files':[p.name for p in out.glob('pbs_*.err') if p.stat().st_size],'archive_sha256':hashlib.sha256(raw).hexdigest(),'scope':design['scope'],'physical_validation':False,'recipient_qualified':False}
 (out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
