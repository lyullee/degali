"""NEW isolated source-stage guards, parity and synthetic failure injections."""
from __future__ import annotations
import argparse
from copy import deepcopy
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
NEW=STUDY/'results/ress_revision_20261023/strict_source_candidate'


def child(package,output,variant,mode):
    sys.path.insert(0,str(package))
    import degadisx.run as api
    import degadisx.core.driver as driver
    import degadisx.core.transient as profiles
    assert Path(api.__file__).resolve().is_relative_to(package.resolve())
    original=api.run_transient; captured=[]
    def run(case,**kwargs):
        if variant.startswith('blanket'):
            case=deepcopy(case);case.gmass0=1.
        if mode!='off':
            kwargs.update(strict_source=True,strict_collection=True,strict_profile=True)
        result=original(case,**kwargs);captured.append(result);return result
    api.run_transient=run
    original_step=driver.rkgst
    if mode.startswith('source_'):
        def fault(fct,outp,prmt,y,weights,ndim=None):
            if mode=='source_exception':raise RuntimeError('injected source exception')
            if mode in ('source_eventtime','source_record_nonfinite'):
                result=original_step(fct,outp,prmt,y,weights,ndim=ndim)
                if mode=='source_eventtime':result.x+=1.
                else:outp.records[-1][3]=float('nan')
                return result
            state=np.asarray(y,float).copy()
            if mode=='source_nonfinite':state[0]=float('nan')
            return SimpleNamespace(x=prmt[0],y=state,
                ihlf=11 if mode=='source_code11' else 13 if mode=='source_code13' else 0)
        driver.rkgst=fault
    if mode=='nobl_premature':
        driver.SourceRun._no_blanket_impl=lambda self:None
    elif mode=='nobl_nonfinite':
        original_nobl=driver.SourceRun._no_blanket_impl
        def corrupt(self):
            result=original_nobl(self);self.records[-1][3]=float('nan');return result
        driver.SourceRun._no_blanket_impl=corrupt
    elif mode=='crfg_nonfinite':
        original_crfg=api.build_source_vectors
        def corrupt(records,**kwargs):
            result=original_crfg(records,**kwargs);result.qstr[-1]=float('nan');return result
        api.build_source_vectors=corrupt
    if mode.startswith(('dense_','gaussian_')):
        stage=mode.split('_')[0];kind=mode.split('_',1)[1];original_profile=profiles.rkgst
        def fail_profile(fct,outp,prmt,y,weights,ndim=None):
            target='._profile.' in fct.__qualname__ and fct.__name__==('fct2' if stage=='gaussian' else 'fct')
            if not target:return original_profile(fct,outp,prmt,y,weights,ndim=ndim)
            if kind=='wrong_horizon':
                result=original_profile(fct,outp,prmt,y,weights,ndim=ndim);result.x-=1.;return result
            state=np.asarray(y,float).copy()
            if kind=='nonfinite':state[0]=float('nan')
            return SimpleNamespace(x=prmt[0],y=state,ihlf=11 if kind=='code11' else 13 if kind=='code13' else 0)
        profiles.rkgst=fail_profile
    try:
        horizon_worker(package,output,variant)
    except driver.SourceIntegrationError as exc:
        write_json(output,dict(mode=mode,exception_type=type(exc).__name__,source_audit=exc.source_audit,
            source_result_returned=False,failed_source_replaced_with_zero=False))
        print(mode,'source failure withheld',flush=True)
        return
    record=json.loads(output.read_text(encoding='utf-8'))
    result=captured[0]
    record.update(source_audit=getattr(result.source,'source_audit',None),
        source_raw_records_finite=bool(np.all(np.isfinite(result.source.raw_records))),
        collection_audits=[getattr(o,'collection_audit',None) for o in result.field.observers],
        profile_audits=[getattr(o,'profile_audit',None) for o in result.field.observers])
    arrays=dict(np.load(output.with_suffix('.npz')))
    arrays['source_raw_records']=result.source.raw_records
    np.savez(output.with_suffix('.npz'),**arrays)
    write_json(output,record)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--worker',action='store_true');p.add_argument('--package',type=Path)
    p.add_argument('--output',type=Path);p.add_argument('--variant');p.add_argument('--mode')
    p.add_argument('--log-name',default='verification')
    args=p.parse_args()
    if args.worker:return child(args.package,args.output,args.variant,args.mode)
    if Path(args.log_name).name!=args.log_name:raise ValueError('single log directory name required')
    logs=NEW/args.log_name;logs.mkdir(exist_ok=False)
    parent=TARGET/'strict_profile_pkg';candidate=NEW/'degadisx_pkg'
    protected={str(p):hashes(p) for p in (TARGET/'degadisx_pkg',TARGET/'strict_collector_pkg',parent,STUDY/'vendor',STUDY/'src',STUDY/'tools')}
    a,b=hashes(parent),hashes(candidate)
    changed=sorted(k for k in a if a[k]!=b[k]);assert changed==['degadisx/core/driver.py','degadisx/run.py']
    variants=('default_explicit','default_variable_state','horizon_explicit','blanket_explicit')
    jobs=[(kind,v,m) for kind,m in (('parent','off'),('candidate','off'),('candidate','on')) for v in variants]
    source_failures=('source_code11','source_code13','source_unexpected','source_nonfinite',
                     'source_eventtime','source_record_nonfinite','source_exception')
    jobs.extend(('candidate','blanket_explicit',m) for m in source_failures)
    jobs.extend(('candidate','default_explicit',m) for m in ('nobl_premature','nobl_nonfinite','crfg_nonfinite'))
    profile_failures=('dense_code11','dense_code13','dense_nonfinite','dense_unexpected',
                      'gaussian_code11','gaussian_code13','gaussian_nonfinite','gaussian_unexpected','gaussian_wrong_horizon')
    jobs.extend(('candidate','horizon_explicit' if m.startswith('gaussian') else 'default_explicit',m) for m in profile_failures)
    commands=[]
    for kind,variant,mode in jobs:
        label=f'{kind}_{variant}_{mode}';package=parent if kind=='parent' else candidate
        cmd=[sys.executable,'-B',str(Path(__file__)),'--worker','--package',str(package),
            '--output',str(logs/(label+'.json')),'--variant',variant,'--mode',mode]
        env=os.environ.copy();env.pop('PYTHONPATH',None);env['PYTHONDONTWRITEBYTECODE']='1'
        result=subprocess.run(cmd,capture_output=True,text=True,env=env,cwd=NEW,timeout=90)
        (logs/(label+'.log')).write_text(result.stdout+result.stderr,encoding='utf-8')
        commands.append(dict(command=cmd,returncode=result.returncode))
        assert result.returncode==0,label
        print(label,'complete',flush=True)
    equalities=[]
    for variant in variants:
        baseline=np.load(logs/f'parent_{variant}_off.npz')
        for mode in ('off','on'):
            actual=np.load(logs/f'candidate_{variant}_{mode}.npz')
            assert set(baseline.files)==set(actual.files)
            assert all(np.array_equal(baseline[k],actual[k],equal_nan=True) for k in baseline.files)
            r=json.loads((logs/f'candidate_{variant}_{mode}.json').read_text(encoding='utf-8'))
            if mode=='on':
                assert r['source_audit']['status']=='OUTER_SOURCE_NUMERICALLY_COMPLETED'
                assert all(s['numerically_completed'] for s in r['source_audit']['stages'])
                assert all(o['failure'] is None for o in r['observers'])
                assert all(s is not None and s['status']=='NUMERICALLY_COMPLETED' for s in r['profile_audits'])
            equalities.append(dict(variant=variant,mode=mode,all_arrays_bitwise_identical=True))
    failures=[]
    for mode in source_failures+('nobl_premature','nobl_nonfinite','crfg_nonfinite'):
        variant='blanket_explicit' if mode.startswith('source') else 'default_explicit'
        r=json.loads((logs/f'candidate_{variant}_{mode}.json').read_text(encoding='utf-8'))
        assert r['source_audit']['status']=='FAILED_SOURCE_FORMATION' and not r['source_result_returned']
        failures.append(dict(mode=mode,failure_retained=True,source_or_observer='source'))
    for mode in profile_failures:
        variant='horizon_explicit' if mode.startswith('gaussian') else 'default_explicit'
        r=json.loads((logs/f'candidate_{variant}_{mode}.json').read_text(encoding='utf-8'))
        assert all(o['failure'] and 'profile integration incomplete' in o['failure'] for o in r['observers'])
        assert all(p['status']=='FAILED_PROFILE_INTEGRATION' for p in r['profile_audits'])
        failures.append(dict(mode=mode,failure_retained=True,source_or_observer='observer'))
    assert all(hashes(Path(p))==v for p,v in protected.items())
    write_json(NEW/'manifest.json',dict(status='STRICT_OUTER_SOURCE_AND_TRANSIENT_RETURNS_TESTED_NOT_DEPLOYED',
        schema='degadisx/strict-source-candidate/2026-10-23',parent_package=str(parent),candidate_package=str(candidate),
        parent_package_hashes=a,candidate_package_hashes=b,changed_files_from_parent=changed,
        protected_source_hashes=protected,protected_sources_unchanged=True,
        commands=commands,baseline_equalities=equalities,failure_tests=failures,
        strict_source_default=False,source_audit_api='SourceResult.source_audit; SourceIntegrationError.source_audit',
        recommended_flags=dict(strict_source=True,strict_collection=True,strict_profile=True),
        inherited_profile_module_identical=True,numerical_source_return_guards_not_physical_validation=True,
        all_nested_roots_quadratures_sorter_checked=False,actual_dense_NH3_campaign_rerun=False,
        future_history_dependence_resolved=False,finite_cloud_boundary_certified=False,
        dense_nh3_tail_achieved=False,assessment_7200_approved=False,
        driver_sha256=sha(Path(__file__)),test_logs=str(logs)))
    print('PASS',len(jobs),'workers;',len(equalities),'parities;',len(failures),'injected failure modes')


if __name__=='__main__':main()
