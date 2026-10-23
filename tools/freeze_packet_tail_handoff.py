"""Freeze NEW reference/handoff evidence without altering existing candidates."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
BASE=STUDY/'results/ress_revision_20261023/conservative_packet_tail_experiment'
OLD=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def hashes(folder):return {str(p.relative_to(folder)):sha(p) for p in folder.rglob('*.py') if '__pycache__' not in p.parts}


def main():
    out=BASE/'handoff_bundle';out.mkdir(exist_ok=False)
    reference=read(BASE/'verification/manifest.json');moment=read(BASE/'moment_verification_continuous/manifest.json')
    assert reference['physical_validation'] is False and moment['dense_nh3_tail_achieved'] is False
    for folder in ('verification','moment_verification_continuous'):
        for name,digest in read(BASE/folder/'manifest.json')['code_snapshot_sha256'].items():
            assert sha(BASE/folder/'code_snapshot'/name)==digest
    for name,key in (('candidate_manifest.json','candidate_vendor_hashes'),
                     ('strict_candidate_manifest.json','strict_package_sha256'),
                     ('strict_profile_manifest.json','candidate_hashes')):
        manifest=read(OLD/name)
        package={'candidate_manifest.json':'degadisx_pkg','strict_candidate_manifest.json':'strict_collector_pkg',
                 'strict_profile_manifest.json':'strict_profile_pkg'}[name]
        for file,digest in manifest[key].items():assert sha(OLD/package/file)==digest
    protected={str(p):sha(p) for root in (STUDY/'vendor',STUDY/'src',STUDY/'tools',OLD)
               for p in root.rglob('*.py') if '__pycache__' not in p.parts}
    command=[sys.executable,'-B','-m','pytest',str(BASE/'test_packet_transport.py'),
        str(BASE/'test_native_moment_handoff.py'),'-q','-p','no:cacheprovider']
    result=subprocess.run(command,capture_output=True,text=True,cwd=BASE,timeout=60)
    (out/'pytest.log').write_text(result.stdout+result.stderr,encoding='utf-8')
    assert result.returncode==0,result.stdout+result.stderr
    assert all(sha(Path(p))==v for p,v in protected.items())
    snapshot=out/'code_snapshot';snapshot.mkdir()
    source=[BASE/name for name in ('packet_transport.py','native_moment_handoff.py',
        'test_packet_transport.py','test_native_moment_handoff.py')]
    source += [ROOT/'tools'/name for name in ('run_packet_tail_reference_experiment.py',
        'run_native_moment_handoff_experiment.py','freeze_packet_tail_handoff.py')]
    for path in source:shutil.copy2(path,snapshot/path.name)
    data=dict(schema='packet-tail-feasibility-handoff/2026-10-23',
        status='REFERENCE_AND_PASSIVE_HANDOFF_ONLY_DENSE_NH3_GOAL_NOT_ACHIEVED',
        tooling_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        reference_manifest_sha256=sha(BASE/'verification/manifest.json'),
        moment_manifest_sha256=sha(BASE/'moment_verification_continuous/manifest.json'),
        code_snapshot_sha256=hashes(snapshot),protected_source_count=len(protected),
        previous_candidates_source_unchanged=True,live_source_files_unchanged=True,
        test_command=command,test_returncode=result.returncode,test_log_sha256=sha(out/'pytest.log'),
        physical_validation=False,dense_nh3_tail_achieved=False,
        original_7200_dense_gas_goal_replaced=False,manuscript_approved=False)
    (out/'manifest.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(result.stdout.strip());print(data['status'])


if __name__=='__main__':main()
