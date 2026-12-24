"""Recover endpoint-ULP Radau control and compare against frozen bounded DOP cases."""
from __future__ import annotations
from collections import Counter
import hashlib,io,json,subprocess,sys,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-endpoint-ulp-radau-20261025';REMOTE='/scratch/r1021a02/ress_actual_primary_finite_carrier_endpoint_ulp_radau_20261025';PYTHON='/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python';SSH=['wsl','-d','Fusion-Local-22.04','--','ssh','-S','/root/.cache/nbcp-nurion/master.sock','-o','BatchMode=yes','r1021a02@nurion.ksc.re.kr']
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
 dopdir=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-bounded-integrator-20261025'/'snapshot_a03';dop=[]
 for p in dopdir.glob('case_*.json'):
  r=json.loads(p.read_text())
  if r.get('control_type')=='bounded_dop853_tail' and r.get('diameter_m')==200e-6 and r.get('tail_liquid_fraction')==1e-6:dop.append(r)
 key=lambda r:(r['source_family'],r['source_pipe_diameter_mm'],r['source_bin'],r['air_to_initial_liquid_mass_ratio'])
 lookup={key(r):r for r in dop};compare=[]
 for r in rows:
  q=lookup.get(key(r))
  if not q or not r.get('tail'):compare.append({'index':r['index'],'reason':'missing comparable DOP or Radau tail'});continue
  tv=r['tail']['liquid_extinction_time_s'];td=q['tail']['liquid_extinction_time_s'];hv=r['tail']['total_enthalpy_residual_J'];hd=q['tail']['total_enthalpy_residual_J'];compare.append({'index':r['index'],'radau_extinction_time_s':tv,'dop_extinction_time_s':td,'relative_extinction_difference':abs(tv-td)/max(abs(tv),abs(td),1.),'radau_terminal_enthalpy_residual_J':hv,'dop_terminal_enthalpy_residual_J':hd})
 failures=[x for x in compare if x.get('relative_extinction_difference',0)>1e-5 or 'reason'in x]
 audit={'status':'RECOVERED_ULP_RADAU_NUMERICAL_COMPARISON_NOT_PHYSICALLY_VALIDATED','expected_conditions':len(expected),'recovered_conditions':len(rows),'status_counts':dict(Counter(r['status'] for r in rows)),'invariant_failures':[r['index'] for r in rows if not r.get('invariants_pass')],'bounded_dop_comparison':compare,'bounded_dop_comparison_failures':failures,'remote_manifest_matches_submission':True,'nonempty_stderr_files':[p.name for p in out.glob('pbs_*.err') if p.stat().st_size],'archive_sha256':hashlib.sha256(raw).hexdigest(),'scope':d['scope'],'physical_validation':False,'recipient_qualified':False};(out/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
