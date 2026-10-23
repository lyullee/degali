"""Freeze candidate diagnostic evidence; never approve tail or exposure gates."""
from __future__ import annotations

import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from verify_degadis_tail_candidate import TARGET,STUDY,hashes,sha,write_json


def main():
    prep=json.loads((TARGET/'preparation.json').read_text(encoding='utf-8'))
    protected={key:hashes(STUDY/key) for key in ('vendor','src','tools')}
    assert all(protected[k]==prep['protected_original_hashes'][k] for k in ('vendor','src'))
    original_tools=prep['protected_original_hashes']['tools'];current_tools=protected['tools']
    drift=dict(changed=sorted(k for k in original_tools if k in current_tools and original_tools[k]!=current_tools[k]),
               added=sorted(set(current_tools)-set(original_tools)),deleted=sorted(set(original_tools)-set(current_tools)))
    horizon=json.loads((TARGET/'candidate_manifest.json').read_text(encoding='utf-8'))
    strict=json.loads((TARGET/'strict_candidate_manifest.json').read_text(encoding='utf-8'))
    profile=json.loads((TARGET/'strict_profile_manifest.json').read_text(encoding='utf-8'))
    assert hashes(TARGET/'degadisx_pkg')==horizon['candidate_vendor_hashes']
    assert hashes(TARGET/'strict_collector_pkg')==strict['strict_package_sha256']
    assert hashes(TARGET/'strict_profile_pkg')==profile['candidate_hashes']
    folders=[f'finite_cloud_{v}_frozen' for v in ('synthetic','cold_rectangle_peak','cold_physical_variable_state')]
    folders += [f'endpoint_limit_{v}_frozen' for v in ('synthetic','cold_rectangle_peak')]
    folders += [f'all_collectors_{v}_verified' for v in ('cold_rectangle_peak','cold_physical_variable_state')]
    folders += [f'profile_audit_{v}_selected_cutoff_verified' for v in ('cold_rectangle_peak','cold_physical_variable_state')]
    audit_files=[TARGET/f/'audit.json' for f in folders]
    collection_gates=[]
    for path in audit_files:
        r=json.loads(path.read_text(encoding='utf-8'))
        assert r['finite_cloud_boundary_certified'] is False and r['assessment_7200_approved'] is False
        for key in ('policy_sha256','experimental_policy_sha256'):
            if key in r:assert r[key]==sha(TARGET/'experimental/finite_cloud_support.py')
        if 'collection_completion_gate' in r:
            assert r['collection_completion_gate'] and r['all_collection_observers_audited']
            records=path.parent/r['per_observer_file']
            assert sha(records)==r['per_observer_sha256']
            assert sum(1 for line in records.read_text(encoding='utf-8').splitlines() if line)==r['observer_count']
            collection_gates.append(dict(case=r['case'],observer_count=r['observer_count'],
                status_counts=r['status_counts'],plume_seed_failures=r['plume_seed_failures'],
                transport_profiles_replayed=False,collection_completion_gate=True))
    snapshot=TARGET/'evidence_code_snapshot';snapshot.mkdir(exist_ok=False)
    tools=('verify_degadis_tail_candidate.py','probe_degadis_finite_cloud_candidate.py',
           'audit_degadis_endpoint_limit.py','audit_degadis_strict_collector.py',
           'audit_degadis_all_collectors.py','verify_degadis_strict_candidate.py','finalize_degadis_tail_handoff.py')
    tools += ('verify_degadis_profile_candidate.py','audit_degadis_profiles.py')
    files=[ROOT/'tools'/name for name in tools]
    files += [TARGET/'experimental'/name for name in ('finite_cloud_support.py','test_finite_cloud_support.py')]
    for source in files:shutil.copy2(source,snapshot/source.name)
    testfile=TARGET/'experimental/test_finite_cloud_support.py'
    command=[sys.executable,'-B','-m','pytest',str(testfile),'-q','-p','no:cacheprovider']
    test=subprocess.run(command,capture_output=True,text=True,cwd=TARGET,timeout=30)
    log=TARGET/'finite_cloud_tests.log';log.write_text(test.stdout+test.stderr,encoding='utf-8')
    assert test.returncode==0,test.stderr+test.stdout
    result=dict(schema='degadisx/final-isolated-tail-handoff/2026-10-23',
        status='COLLECTION_COMPLETION_AUDITED_TAIL_UNRESOLVED_NOT_DEPLOYED',
        tooling_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        horizon_commit='876eae278a39dd4e3b6cc5dc5b80e0d84b5efc6e',
        code_snapshot_sha256={p.name:sha(p) for p in snapshot.iterdir()},
        evidence_audit_sha256={str(p.relative_to(TARGET)):sha(p) for p in audit_files},
        horizon_manifest_sha256=sha(TARGET/'candidate_manifest.json'),
        strict_manifest_sha256=sha(TARGET/'strict_candidate_manifest.json'),
        strict_profile_manifest_sha256=sha(TARGET/'strict_profile_manifest.json'),
        test_command=command,test_returncode=test.returncode,test_log_sha256=sha(log),
        collection_completion_gates=collection_gates,
        original_vendor_src_unchanged=True,original_tools_hash_unchanged=original_tools==current_tools,
        observed_concurrent_tools_drift=drift,concurrent_tools_restored_or_overwritten=False,
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False,
        full_event_exposure_approved=False)
    write_json(TARGET/'finite_cloud_manifest.json',result)
    print(test.stdout.strip())
    print('PASS: candidate packages frozen; collection gates recorded; tail/exposure gates remain false')


if __name__=='__main__':main()
