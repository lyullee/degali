"""Compare strict-collector candidate defaults and test failure propagation."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from verify_degadis_tail_candidate import TARGET,STUDY,hashes,sha,write_json,worker as horizon_worker


def child(package,output,variant,mode):
    sys.path.insert(0,str(package))
    import degadisx.run as native
    import degadisx.core.transient as supervisor
    original=native.run_transient
    captured=[]
    def run(*args,**kwargs):
        if mode!='off':kwargs['strict_collection']=True
        out=original(*args,**kwargs);captured.append(out)
        return out
    native.run_transient=run
    if mode in ('code11','premature','nonfinite'):
        def faulty_integrator(fct,outp,prmt,y,weights,ndim=None):
            state=np.asarray(y,float).copy()
            code=11 if mode=='code11' else 0
            end=prmt[0] if mode in ('code11','premature') else prmt[1]
            if mode=='nonfinite':state[0]=float('nan')
            return SimpleNamespace(x=end,y=state,ihlf=code)
        supervisor.rkgst=faulty_integrator
    horizon_worker(package,output,variant)
    r=json.loads(output.read_text(encoding='utf-8'))
    r['strict_mode']=mode
    r['collection_audits']=[getattr(o,'collection_audit',None) for o in captured[0].field.observers]
    write_json(output,r)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--worker',action='store_true');p.add_argument('--package',type=Path)
    p.add_argument('--output',type=Path);p.add_argument('--variant');p.add_argument('--mode')
    p.add_argument('--log-name',default='strict_candidate_test_logs')
    args=p.parse_args()
    if args.worker:return child(args.package,args.output,args.variant,args.mode)
    baseline=TARGET/'degadisx_pkg';strict=TARGET/'strict_collector_pkg'
    before=hashes(baseline);after=hashes(strict)
    changed=sorted(k for k in before if before[k]!=after[k])
    assert changed==['degadisx/core/transient.py','degadisx/run.py'] and set(before)==set(after)
    if Path(args.log_name).name!=args.log_name or args.log_name in ('.','..'):raise ValueError('single log directory name required')
    logs=TARGET/args.log_name;logs.mkdir(exist_ok=False)
    cases=('default','default_explicit','default_variable_state')
    jobs=[(kind,variant,mode) for kind,mode in (('horizon','off'),('strict','off'),('strict','on')) for variant in cases]
    jobs.extend([('strict','default_explicit',mode) for mode in ('code11','premature','nonfinite')])
    commands=[]
    for kind,variant,mode in jobs:
        package=baseline if kind=='horizon' else strict
        label=f'{kind}_{variant}_{mode}';output=logs/(label+'.json')
        cmd=[sys.executable,'-B',str(Path(__file__).resolve()),'--worker','--package',str(package),
             '--output',str(output),'--variant',variant,'--mode',mode]
        env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env.pop('PYTHONPATH',None)
        r=subprocess.run(cmd,capture_output=True,text=True,cwd=TARGET,env=env,timeout=60)
        (logs/(label+'.log')).write_text(r.stdout+r.stderr,encoding='utf-8')
        commands.append(dict(command=cmd,returncode=r.returncode))
        assert r.returncode==0,label
        print(label,'completed',flush=True)
    equalities=[]
    for variant in cases:
        x=np.load(logs/f'horizon_{variant}_off.npz')
        baseline_record=json.loads((logs/f'horizon_{variant}_off.json').read_text(encoding='utf-8'))
        for mode in ('off','on'):
            y=np.load(logs/f'strict_{variant}_{mode}.npz')
            assert set(x.files)==set(y.files)
            assert all(np.array_equal(x[k],y[k],equal_nan=True) for k in x.files)
            record=json.loads((logs/f'strict_{variant}_{mode}.json').read_text(encoding='utf-8'))
            for key in ('transient_handoff','snapshot_times','observers'):
                assert record[key]==baseline_record[key],key
            if mode=='on':
                assert all(a is not None and a['ihlf']==0 and a['state_finite'] and a['source_length_positive']
                           and abs(a['last_time_s']-a['expected_end_time_s'])<=1e-9 for a in record['collection_audits'])
            equalities.append(dict(variant=variant,strict_mode=mode,all_arrays_identical=True,array_count=len(x.files)))
    failures=[]
    for mode in ('code11','premature','nonfinite'):
        r=json.loads((logs/f'strict_default_explicit_{mode}.json').read_text(encoding='utf-8'))
        assert all(o['failure'] and 'collector integration incomplete' in o['failure'] and o['row_count']==0 for o in r['observers'])
        assert all(a is not None for a in r['collection_audits'])
        failures.append(dict(mode=mode,all_failures_retained=True,observer_count=len(r['observers'])))
    prep=json.loads((TARGET/'preparation.json').read_text(encoding='utf-8'))
    protected={key:hashes(STUDY/key) for key in ('vendor','src','tools')}
    assert all(protected[k]==prep['protected_original_hashes'][k] for k in ('vendor','src'))
    old=prep['protected_original_hashes']['tools'];now=protected['tools']
    drift=dict(changed=sorted(k for k in old if k in now and old[k]!=now[k]),
               added=sorted(set(now)-set(old)),deleted=sorted(set(old)-set(now)))
    write_json(TARGET/'strict_candidate_manifest.json',dict(schema='degadisx/strict-collector-candidate/2026-10-23',
        status='STRICT_COLLECTION_OPT_IN_TESTED_NOT_DEPLOYED',strict_default=False,
        strict_package=str(strict),horizon_package_sha256=before,strict_package_sha256=after,
        changed_files_from_horizon_candidate=changed,baseline_equalities=equalities,
        failure_detection_tests=failures,commands=commands,logs=str(logs),
        original_vendor_src_unchanged=True,original_tools_hash_unchanged=old==now,
        observed_concurrent_tools_drift=drift,concurrent_tools_restored_or_overwritten=False,
        builder_sha256=sha(Path(__file__)),
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False))
    print('PASS: defaults and strict-on successful calculations identical; 3 failure modes retained')


if __name__=='__main__':main()
