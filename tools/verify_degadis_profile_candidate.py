"""Strict profile candidate parity and stage-specific failure injection."""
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
    import degadisx.run as api
    import degadisx.core.transient as native
    original=api.run_transient;captured=[]
    def run(*args,**kwargs):
        if mode!='off':kwargs.update(strict_profile=True,strict_collection=True)
        result=original(*args,**kwargs);captured.append(result);return result
    api.run_transient=run
    original_step=native.rkgst
    if mode in ('dense_code11','Gaussian_code11','unexpected_return','nonfinite'):
        def injected(fct,outp,prmt,y,weights,ndim=None):
            profile='._profile.' in fct.__qualname__
            target=profile and ((mode=='Gaussian_code11' and fct.__name__=='fct2') or
                (mode!='Gaussian_code11' and fct.__name__=='fct'))
            if not target:return original_step(fct,outp,prmt,y,weights,ndim=ndim)
            state=np.asarray(y,float).copy()
            if mode=='nonfinite':state[0]=float('nan')
            return SimpleNamespace(x=prmt[0],y=state,ihlf=11 if mode.endswith('code11') else 0)
        native.rkgst=injected
    horizon_worker(package,output,variant)
    record=json.loads(output.read_text(encoding='utf-8'))
    record['profile_audits']=[getattr(o,'profile_audit',None) for o in captured[0].field.observers]
    record['collection_audits']=[getattr(o,'collection_audit',None) for o in captured[0].field.observers]
    write_json(output,record)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--worker',action='store_true');p.add_argument('--package',type=Path)
    p.add_argument('--output',type=Path);p.add_argument('--variant');p.add_argument('--mode')
    p.add_argument('--log-name',default='strict_profile_test_logs')
    args=p.parse_args()
    if args.worker:return child(args.package,args.output,args.variant,args.mode)
    parent=TARGET/'strict_collector_pkg';candidate=TARGET/'strict_profile_pkg'
    a=hashes(parent);b=hashes(candidate)
    assert sorted(k for k in a if a[k]!=b[k])==['degadisx/core/transient.py','degadisx/run.py'] and set(a)==set(b)
    if Path(args.log_name).name!=args.log_name or args.log_name in ('.','..'):raise ValueError('single log directory name required')
    logs=TARGET/args.log_name;logs.mkdir(exist_ok=False)
    variants=('default_explicit','default_variable_state','horizon_explicit')
    jobs=[(kind,v,mode) for kind,mode in (('collector','off'),('profile','off'),('profile','on')) for v in variants]
    jobs.extend(('profile','horizon_explicit' if mode=='Gaussian_code11' else 'default_explicit',mode)
                for mode in ('dense_code11','Gaussian_code11','unexpected_return','nonfinite'))
    for kind,variant,mode in jobs:
        package=parent if kind=='collector' else candidate
        label=f'{kind}_{variant}_{mode}'
        cmd=[sys.executable,'-B',str(Path(__file__)),'--worker','--package',str(package),
             '--output',str(logs/(label+'.json')),'--variant',variant,'--mode',mode]
        env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env.pop('PYTHONPATH',None)
        result=subprocess.run(cmd,capture_output=True,text=True,cwd=TARGET,env=env,timeout=60)
        (logs/(label+'.log')).write_text(result.stdout+result.stderr,encoding='utf-8')
        assert result.returncode==0,label
        print(label,'complete',flush=True)
    equalities=[]
    for variant in variants:
        x=np.load(logs/f'collector_{variant}_off.npz')
        for mode in ('off','on'):
            y=np.load(logs/f'profile_{variant}_{mode}.npz')
            assert set(x.files)==set(y.files) and all(np.array_equal(x[k],y[k],equal_nan=True) for k in x.files)
            r=json.loads((logs/f'profile_{variant}_{mode}.json').read_text(encoding='utf-8'))
            if mode=='on':
                assert all(p is not None and p['status']=='NUMERICALLY_COMPLETED' and
                    all(s['numerically_completed'] for s in p['stages']) for p in r['profile_audits'])
            equalities.append(dict(variant=variant,mode=mode,arrays_identical=True))
    failures=[]
    for mode in ('dense_code11','Gaussian_code11','unexpected_return','nonfinite'):
        variant='horizon_explicit' if mode=='Gaussian_code11' else 'default_explicit'
        r=json.loads((logs/f'profile_{variant}_{mode}.json').read_text(encoding='utf-8'))
        assert all(o['failure'] and 'profile integration incomplete' in o['failure'] for o in r['observers'])
        assert all(p is not None and p['status']=='FAILED_PROFILE_INTEGRATION' for p in r['profile_audits'])
        failures.append(dict(mode=mode,all_failures_retained=True))
    prep=json.loads((TARGET/'preparation.json').read_text(encoding='utf-8'))
    assert all(hashes(STUDY/k)==prep['protected_original_hashes'][k] for k in ('vendor','src'))
    write_json(TARGET/'strict_profile_manifest.json',dict(schema='degadisx/strict-profile-candidate/2026-10-23',
        status='STRICT_PROFILE_OPT_IN_TESTED_NOT_DEPLOYED',parent='strict_collector_pkg',
        parent_hashes=a,candidate_hashes=b,strict_profile_default=False,baseline_equalities=equalities,
        stage_failure_tests=failures,test_logs=str(logs),driver_sha256=sha(Path(__file__)),
        original_vendor_src_unchanged=True,finite_cloud_boundary_certified=False,nh3_tail_qualified=False,
        assessment_7200_approved=False))
    print('PASS: profile stage guards tested; default/cutoff/horizon parity retained')


if __name__=='__main__':main()
