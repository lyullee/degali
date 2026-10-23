"""Freeze the new source candidate and companion diagnostics without deployment."""
from __future__ import annotations
from pathlib import Path
import shutil
import subprocess
import sys
from verify_degadis_tail_candidate import STUDY,TARGET,hashes,sha,write_json

ROOT=Path(__file__).resolve().parents[1]
NEW=STUDY/'results/ress_revision_20261023/strict_source_candidate'
BASE=STUDY/'results/ress_revision_20261023/conservative_packet_tail_experiment'
MASS=STUDY/'results/ress_revision_20261023/native_mass_sorter_experiment'


def main():
    out=NEW/'handoff_bundle';out.mkdir(exist_ok=False)
    protected={str(p):hashes(p) for p in (TARGET/'degadisx_pkg',TARGET/'strict_collector_pkg',TARGET/'strict_profile_pkg',STUDY/'vendor',STUDY/'src',STUDY/'tools')}
    tests=[BASE/'test_packet_transport.py',BASE/'test_native_moment_handoff.py',MASS/'test_native_mass_sorter.py']
    command=[sys.executable,'-B','-m','pytest',*[str(p) for p in tests],'-q','-p','no:cacheprovider']
    result=subprocess.run(command,capture_output=True,text=True,cwd=BASE,timeout=60)
    (out/'pytest.log').write_text(result.stdout+result.stderr,encoding='utf-8')
    assert result.returncode==0,result.stdout+result.stderr
    sources=list((NEW/'degadisx_pkg').rglob('*.py'))
    sources += [MASS/'native_mass_sorter.py',MASS/'test_native_mass_sorter.py']
    sources += [ROOT/'tools'/s for s in ('verify_degadis_source_candidate.py','audit_degadis_source_future_history.py',
        'run_native_mass_sorter_experiment.py','audit_native_sorter_shape_moments.py','freeze_strict_source_handoff.py')]
    sources += [STUDY/'planning/DEGADIS_strict_source_and_native_tail_handoff_20261023.md']
    copied={}
    for i,path in enumerate(sources):
        target=out/'source_snapshot'/str(i)/path.name;target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(path,target);copied[str(path)]=dict(sha256=sha(path),snapshot=str(target))
    assert all(hashes(Path(p))==v for p,v in protected.items())
    write_json(out/'manifest.json',dict(status='SOURCE_RETURN_GUARDS_AND_STORED_DOMAIN_RECONSTRUCTION_ONLY',
        protected_source_hashes=protected,protected_sources_unchanged=True,source_snapshot=copied,
        pytest_command=command,pytest_returncode=result.returncode,
        source_worker_manifest=str(NEW/'manifest.json'),
        future_dependence_manifest=str(NEW/'future_history_verified/manifest.json'),
        mass_manifest=str(MASS/'verification/manifest.json'),
        moment_manifest=str(MASS/'shape_moment_verification/manifest.json'),
        dense_nh3_tail_achieved=False,future_history_dependence_resolved=False,
        actual_NH3_campaign_recalculated=False,assessment_7200_approved=False,
        deployed=False,remote_pushed=False))
    print(result.stdout.strip());print('Frozen',len(sources),'files')


if __name__=='__main__':main()
