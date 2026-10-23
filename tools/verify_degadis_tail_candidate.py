"""Build and test an isolated copy of the research DEGADISx vendor.

Preparation copies existing files only. Model edits are applied separately
as a narrow patch. Workers import ONLY the selected vendor package and never
change the active research vendor, source, or tools.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
TARGET=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hashes(folder):
    return {str(p.relative_to(folder)).replace('\\','/'):sha(p) for p in sorted(folder.rglob('*'))
            if p.is_file() and '__pycache__' not in p.parts and p.suffix!='.pyc'}


def write_json(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def prepare():
    if TARGET.exists():
        raise FileExistsError(f'Candidate must be new; refusing to overwrite {TARGET}')
    TARGET.mkdir()
    protected={key:hashes(STUDY/key) for key in ('vendor','src','tools')}
    source=STUDY/'vendor/degadisx_pkg'
    baseline=TARGET/'baseline_vendor_snapshot/degadisx_pkg'
    candidate=TARGET/'degadisx_pkg'
    ignore=shutil.ignore_patterns('__pycache__','*.pyc')
    shutil.copytree(source,baseline,ignore=ignore)
    shutil.copytree(source,candidate,ignore=ignore)
    src_hash=hashes(source)
    assert src_hash==hashes(baseline)==hashes(candidate)
    info=dict(schema='degadisx/isolated-tail-candidate-preparation/2026-10-23',
        source_vendor=str(source),baseline_snapshot=str(baseline),candidate=str(candidate),
        upstream_horizon_commit='876eae278a39dd4e3b6cc5dc5b80e0d84b5efc6e',
        protected_original_hashes=protected,source_vendor_hashes=src_hash,
        original_copy_identical=True,copy_excluded=['__pycache__','*.pyc'])
    write_json(TARGET/'preparation.json',info)
    print('Prepared exact source copies:',len(src_hash),'files; namespace degadisx retained')


def worker(package,output,variant):
    import numpy as np
    sys.path.insert(0,str(package))
    import degadisx
    import degadisx.run as native
    from degadisx.core.atmosphere import stability_defaults
    from degadisx.core.constants import RGAS
    from degadisx.core.thermo import AmbientConditions,GasProperties,Thermo,LegacyBackend
    from degadisx.io.inp import Case,SourceTable
    from degadisx.core.transient import TransientRun
    from degadisx.core.observer import release_times,ObserverKinematics
    actual=Path(native.__file__).resolve()
    assert actual.is_relative_to(package.resolve()),actual

    def build_case():
        T=293.15;mw=146.06;n=6
        gas=GasProperties(name='SF6',mw=mw,temp=T,rho=mw/(RGAS*T),
            cpk=mw*600-33300,cpp=1.,ulc=.05,llc=1e-5,zzc=0.)
        ambient=AmbientConditions(tamb=T,pamb=1.,humid=0.,tsurf=T,isofl=0,ihtfl=0,iwtfl=0)
        source=SourceTable(time=np.array([0.,1.,20.,20.1,21.1,22.1]),
            rate=np.array([.2,.2,.2,.2,0.,0.]),radius=np.full(n,1.5),wc=np.ones(n),
            temp=np.full(n,T),fracv=np.zeros(n),enthalpy=np.zeros(n),rho=np.full(n,gas.rho))
        if 'variable_state' in variant:
            source.wc[:]=[.6,.8,.7,.7,.7,.7]
            source.temp[:]=[270.,280.,285.,285.,285.,285.]
            th=Thermo(gas=gas,ambient=ambient,backend=LegacyBackend())
            th.reference_enthalpies()
            for i in range(n):
                wa=1.-source.wc[i]
                source.enthalpy[i]=th.enthalpy(source.wc[i],wa,source.temp[i])
                source.rho[i]=th.properties(source.wc[i],wa,source.enthalpy[i],ifl=-1,temp=source.temp[i]).rho
        stab=stability_defaults(.03,4,60.)
        return Case(titles=['isolated finite adiabatic heavy gas','','',''],u0=2.,z0=10.,zr=.03,
            istab=4,oodist=3.,avtime=60.,indvel=1,rml=stab.rml,gas=gas,ambient=ambient,
            relhum=0.,yclow=1e-5,gmass0=0.,source=source,steady_state=False,
            density_table=None,stability=stab)

    case=build_case()
    original_source={k:v.copy() for k,v in vars(case.source).items() if isinstance(v,np.ndarray)}
    original_humsrc=case.ambient.humsrc
    horizon=7200. if variant.startswith('horizon') else None
    explicit=variant!='default'
    def release_grid(bounds):
        if variant=='horizon_nine':
            fractions=(np.arange(9)+.5)/9
        else:
            fractions=np.array([.08,.24,.43,.69,.92])
        return bounds[0]+fractions*(bounds[1]-bounds[0])
    kwargs=dict(times=np.array([60.,120.,7200.]),sigxfl=False,backend='legacy')
    if explicit:kwargs['observer_release_times']=release_grid
    if horizon is not None or variant=='none_explicit':kwargs['profile_end_time_s']=horizon
    start=time.perf_counter()
    if variant=='failure_retention':
        def fail_collection(*args,**kwargs):
            raise RuntimeError('isolated synthetic collection failure')
        TransientRun._collect=fail_collection
    if variant=='invalid_horizon_checks':
        rejected=[]
        for value in (float('nan'),float('inf'),0.,-1.):
            try:native.run_transient(None,profile_end_time_s=value)
            except ValueError as error:
                assert 'profile_end_time_s' in str(error)
                rejected.append(str(value))
            else:raise AssertionError('invalid horizon accepted')
        try:
            native.run_transient(case,observer_release_times=lambda b:np.array([b[1],b[0],b[0]]))
        except ValueError as error:
            assert 'observer release grid' in str(error)
        else:raise AssertionError('invalid release grid accepted')
        write_json(output,dict(invalid_horizons_rejected=rejected,invalid_release_grid_rejected=True,
            imported_run=str(actual),case='invalid-option-contracts-only'))
        print('invalid option contracts passed',flush=True)
        return
    out=native.run_transient(case,**kwargs)
    elapsed=time.perf_counter()-start
    source_untouched=all(np.array_equal(getattr(case.source,k),v) for k,v in original_source.items())
    source_untouched=source_untouched and case.ambient.humsrc==original_humsrc
    arrays={f'observer_{i}':o.rows for i,o in enumerate(out.field.observers)}
    arrays.update({f'snapshot_{i}':s.rows for i,s in enumerate(out.snapshots)})
    arrays['release_times']=out.release_times
    arrays['requested_times']=out.times
    for k,v in vars(out.source.vectors).items():
        if isinstance(v,np.ndarray):arrays['source_vector_'+k]=v
    np.savez(output.with_suffix('.npz'),**arrays)
    records=[dict(index=o.index,t0=o.t0,row_count=len(o.rows),
        last_time_s=float(o.rows[-1,1]) if len(o.rows) else None,
        failure=o.failure,termination=getattr(o,'profile_termination_reason',None),
        erate=o.erate,b=o.b,sz0=o.sz0,cc0=o.cc0,transition=o.transition,xv=o.xv,n_dense=o.n_dense)
        for o in out.field.observers]
    h=out.transient_handoff
    # Verify the saved release grid, not merely its length.
    anchors=release_times(ObserverKinematics(alpha=out.source.alpha,aleph=h['aleph'],rmax=h['rmax']),
                         out.source.vectors,h['tend'],2)
    # The callback receives the same natural bounds used by TransientRun.
    half=(anchors[1]-anchors[0])/2
    expected=release_grid((anchors[0]-half,anchors[1]+half)) if explicit else out.release_times
    result=dict(variant=variant,imported_package=str(Path(degadisx.__file__).resolve()),
        imported_run=str(actual),elapsed_s=elapsed,requested_horizon_s=horizon,
        source_case_not_mutated=source_untouched,
        explicit_release_grid_exact=bool(np.array_equal(out.release_times,expected)),
        transient_handoff=h,snapshot_times=[float(s.time) for s in out.snapshots],observers=records,
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False)
    write_json(output,result)
    print(variant,'observers',len(records),'runtime',round(elapsed,3),flush=True)


def verify(log_name='test_logs'):
    import numpy as np
    prep=json.loads((TARGET/'preparation.json').read_text(encoding='utf-8'))
    baseline=Path(prep['baseline_snapshot']);candidate=Path(prep['candidate'])
    original=prep['source_vendor_hashes']
    assert hashes(baseline)==original,'Frozen baseline changed'
    current=hashes(candidate)
    changed=sorted(k for k in original if current.get(k)!=original[k])
    assert changed==['degadisx/core/transient.py','degadisx/run.py'],changed
    assert set(current)==set(original),'Only existing model files may change'
    if Path(log_name).name!=log_name or log_name in ('.','..'):
        raise ValueError('single directory name required')
    log=TARGET/log_name;log.mkdir(exist_ok=False)
    jobs=[('baseline','default'),('candidate','default'),('baseline','default_explicit'),
          ('candidate','default_explicit'),('candidate','none_explicit'),
          ('candidate','horizon_explicit'),('candidate','horizon_nine'),
          ('baseline','default_variable_state'),('candidate','default_variable_state'),
          ('candidate','horizon_variable_state'),('baseline','failure_retention'),
          ('candidate','failure_retention'),('candidate','invalid_horizon_checks')]
    commands=[]
    for engine,variant in jobs:
        package=baseline if engine=='baseline' else candidate
        output=log/f'{engine}_{variant}.json'
        command=[sys.executable,'-B',str(Path(__file__).resolve()),'--worker',str(package),
                 '--output',str(output),'--variant',variant]
        env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env.pop('PYTHONPATH',None)
        r=subprocess.run(command,text=True,capture_output=True,env=env,cwd=TARGET,timeout=90)
        (log/f'{engine}_{variant}.log').write_text(r.stdout+r.stderr,encoding='utf-8')
        commands.append(dict(command=command,returncode=r.returncode))
        if r.returncode:
            raise RuntimeError(f'Worker failed; see {engine}_{variant}.log')
        print(r.stdout.strip(),flush=True)
        data=json.loads(output.read_text(encoding='utf-8'))
        if variant!='invalid_horizon_checks':
            assert data['source_case_not_mutated'] and data['explicit_release_grid_exact']
    equalities=[]
    for left,right in [('baseline_default','candidate_default'),
                       ('baseline_default_explicit','candidate_default_explicit'),
                       ('baseline_default_explicit','candidate_none_explicit'),
                       ('baseline_default_variable_state','candidate_default_variable_state'),
                       ('baseline_failure_retention','candidate_failure_retention')]:
        a=np.load(log/f'{left}.npz');b=np.load(log/f'{right}.npz')
        assert set(a.files)==set(b.files)
        assert all(np.array_equal(a[k],b[k],equal_nan=True) for k in a.files)
        x=json.loads((log/f'{left}.json').read_text(encoding='utf-8'))
        y=json.loads((log/f'{right}.json').read_text(encoding='utf-8'))
        for k in ('transient_handoff','snapshot_times'):
            assert x[k]==y[k],k
        # Only new termination metadata is intentionally different.
        for aa,bb in zip(x['observers'],y['observers']):
            assert {k:v for k,v in aa.items() if k!='termination'}=={k:v for k,v in bb.items() if k!='termination'}
        equalities.append(dict(left=left,right=right,all_arrays_bitwise_identical=True,
                               observer_states_failures_handoff_equal=True,array_count=len(a.files)))
    horizons=[]
    for label in ('candidate_horizon_explicit','candidate_horizon_nine','candidate_horizon_variable_state'):
        r=json.loads((log/f'{label}.json').read_text(encoding='utf-8'))
        assert r['source_case_not_mutated'] and r['explicit_release_grid_exact']
        assert all(o['last_time_s']==7200 and o['failure'] is None
                   and o['termination']=='REQUESTED_TIME_REACHED' for o in r['observers'])
        assert 7200. in r['snapshot_times']
        horizons.append(dict(label=label,all_observers_reach_7200=True,nobs=len(r['observers']),
                             source_case_not_mutated=True,explicit_release_grid_exact=True))
    failure=json.loads((log/'candidate_failure_retention.json').read_text(encoding='utf-8'))
    assert all(o['row_count']==0 and o['failure']=='RuntimeError: isolated synthetic collection failure'
               for o in failure['observers'])
    # Local extension methods must remain syntactically identical to source.
    def node(path,classname,function):
        t=ast.parse(path.read_text(encoding='utf-8-sig'))
        c=next(n for n in t.body if isinstance(n,ast.ClassDef) and n.name==classname)
        return ast.dump(next(n for n in c.body if isinstance(n,ast.FunctionDef) and n.name==function),include_attributes=False)
    preserved=[]
    for cls,fun in [('TransientRun','run'),('TransientRun','_crossings'),('TransientRun','_collect'),('TransientRun','_seed_plume')]:
        assert node(baseline/'degadisx/core/transient.py',cls,fun)==node(candidate/'degadisx/core/transient.py',cls,fun)
        preserved.append(cls+'.'+fun)
    after={key:hashes(STUDY/key) for key in ('vendor','src','tools')}
    assert after==prep['protected_original_hashes'],'Protected original files changed'
    manifest=dict(schema='degadisx/horizon-only-candidate-verification/2026-10-23',
        status='HORIZON_CANDIDATE_TESTED_NOT_DEPLOYED',namespace='degadisx',
        candidate_root=str(candidate),upstream_horizon_commit=prep['upstream_horizon_commit'],
        builder_sha256=sha(Path(__file__)),changed_vendor_files=changed,
        source_vendor_hashes=original,candidate_vendor_hashes=current,
        preserved_methods_ast_equal=preserved,baseline_equalities=equalities,horizon_checks=horizons,
        worker_commands=commands,original_vendor_src_tools_unchanged=True,
        test_log_directory=str(log),failure_injection_retained=True,invalid_option_contracts_passed=True,
        protected_file_counts={k:len(v) for k,v in after.items()},
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,
        assessment_7200_approved=False,whole_event_exposure_approved=False)
    write_json(TARGET/'candidate_manifest.json',manifest)
    print('PASS:',len(jobs),'isolated workers; original vendor/src/tools unchanged')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare',action='store_true')
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--worker',type=Path)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--variant')
    parser.add_argument('--log-name',default='test_logs')
    args=parser.parse_args()
    if args.prepare:prepare()
    elif args.verify:verify(args.log_name)
    elif args.worker:worker(args.worker,args.output,args.variant)
    else:parser.error('select prepare, verify, or worker')
