"""Read-only recovery for independent v2-Radau and sparse-air classification."""
from __future__ import annotations
from collections import Counter
import hashlib,io,json,subprocess,sys,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-failure-classification-20261025';REMOTE='/scratch/r1021a02/ress_actual_primary_finite_carrier_failure_classification_20261025';PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python';SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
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
''';f=subprocess.run(SSH+[f'{PYTHON} -'],input=code.encode(),capture_output=True,timeout=240)
 if f.returncode:raise RuntimeError(f.stderr.decode(errors='replace'))
 raw=f.stdout;(out/'snapshot.tar.gz').write_bytes(raw)
 with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as a:a.extractall(out,filter='data')
 d=json.loads((BASE/'design.json').read_text());
 if json.loads((BASE/'manifest.json').read_text())!=json.loads((out/'manifest.json').read_text()):raise AssertionError('remote manifest mismatch')
 expected={r['index']:r for r in d['cases']};rows=[]
 for p in sorted(out.glob('case_*.json')):
  r=json.loads(p.read_text());o=expected.get(r['index'])
  if o is None or any(r.get(k)!=v for k,v in o.items()):raise AssertionError(f'design mismatch {p.name}')
  rows.append(r)
 if len(rows)!=len(expected) or {r['index'] for r in rows}!=set(expected):raise AssertionError(f'incomplete recovery {len(rows)}/{len(expected)}')
 radau=[r for r in rows if r['control_type']=='radau_v2_all_gas_control'];sparse=[r for r in rows if r['control_type']=='sparse_air_phase_scope_screen']
 audit={'status':'RECOVERED_FAILURE_CLASSIFICATION_NOT_PHYSICALLY_VALIDATED','expected_conditions':len(expected),'recovered_conditions':len(rows),'status_counts':dict(Counter(r['status'] for r in rows)),'radau_v2_invariant_failures':[r['index'] for r in radau if not r.get('invariants_pass')],'radau_v2_actual_rollbacks':[r['index'] for r in radau if r.get('rollback_total',0)>0],'sparse_air_status_counts':dict(Counter(r['status']+'|'+str(r.get('terminal_reason')) for r in sparse)),'sparse_air_phase_branch_failures':[r['index'] for r in sparse if r.get('he_phase_branch')!='LIQUID_RETAINING_HE'],'sparse_air_numerical_failures':[r['index'] for r in sparse if r['status']=='NUMERICAL_FAILURE_RETAINED'],'max_abs_radau_tail_enthalpy_residual_J':max((abs(r.get('total_enthalpy_residual_J') or 0.) for r in radau),default=None),'remote_manifest_matches_submission':True,'nonempty_stderr_files':[p.name for p in out.glob('pbs_*.err') if p.stat().st_size],'archive_sha256':hashlib.sha256(raw).hexdigest(),'scope':d['scope'],'physical_validation':False,'recipient_qualified':False};(out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
