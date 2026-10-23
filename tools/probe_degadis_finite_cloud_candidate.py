"""Source-edge/collection and partial receptor experiments in the isolated vendor."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import warnings
import pickle
from dataclasses import replace

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
CANDIDATE=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'
sys.path[:0]=[str(CANDIDATE/'degadisx_pkg'),str(CANDIDATE/'experimental')]
from finite_cloud_support import continuous_release_domain,probe_collection,source_kernel_receptor_diagnostic,source_collection_contaminant_integral
from degadisx.core.atmosphere import StabilityDefaults,stability_defaults
from degadisx.core.constants import RGAS
from degadisx.core.thermo import AmbientConditions,GasProperties
from degadisx.core.transient import TransientRun,ObserverResult
from degadisx.core.timesort import TimeSort
from degadisx.io.inp import Case,SourceTable
from degadisx.run import run_source,_downwind,_er2
from degadisx.io.params import read_er1,ER1_FIELDS


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path,value):path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def build_synthetic():
    T=293.15;mw=146.06;n=6
    gas=GasProperties(name='SF6',mw=mw,temp=T,rho=mw/(RGAS*T),cpk=mw*600-33300,cpp=1.,ulc=.05,llc=1e-5,zzc=0.)
    ambient=AmbientConditions(tamb=T,pamb=1.,humid=0.,tsurf=T,isofl=0,ihtfl=0,iwtfl=0)
    source=SourceTable(time=np.array([0.,1.,20.,20.1,21.1,22.1]),rate=np.array([.2,.2,.2,.2,0.,0.]),
        radius=np.full(n,1.5),wc=np.ones(n),temp=np.full(n,T),fracv=np.zeros(n),enthalpy=np.zeros(n),rho=np.full(n,gas.rho))
    stab=stability_defaults(.03,4,60.)
    return Case(titles=['finite source-edge audit','','',''],u0=2.,z0=10.,zr=.03,istab=4,
        oodist=3.,avtime=60.,indvel=1,rml=stab.rml,gas=gas,ambient=ambient,relhum=0.,yclow=1e-5,
        gmass0=0.,source=source,steady_state=False,density_table=None,stability=stab),None,{}


def load_frozen_nh3():
    manifest=STUDY/'results/ress_revision_20261023/source_history_comparison/source_arms.json'
    items=json.loads(manifest.read_text(encoding='utf-8'))
    arm=next(r for r in items['records'] if r['family']=='cold' and r['variant']=='rectangle_peak')
    designfile=STUDY/'results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/design.json'
    design=json.loads(designfile.read_text(encoding='utf-8'))
    frozen=design['variants'][0]
    arrayfile=STUDY/frozen['source_arrays'];template=STUDY/design['case_template']
    assert sha(arrayfile)==frozen['source_arrays_sha256']==arm['sha256']
    assert sha(template)==design['case_template_sha256']
    raw=json.loads(template.read_text(encoding='utf-8'))
    raw['gas']=GasProperties(**raw['gas']);raw['ambient']=AmbientConditions(**raw['ambient'])
    raw['stability']=StabilityDefaults(**raw['stability'])
    with np.load(arrayfile) as a:raw['source']=SourceTable(**{k:a[k].copy() for k in a.files})
    transport=STUDY/'results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/transport'
    reports=list(transport.glob('*_v174.json'))
    assert len(reports)==1
    old=json.loads(reports[0].read_text(encoding='utf-8'))
    raw['yclow']=old['source_handoff_used']['yclow']
    er1=reports[0].with_suffix('.er1')
    inputs={str(p):sha(p) for p in (manifest,designfile,arrayfile,template,reports[0],er1)}
    return Case(**raw),er1,dict(frozen_inputs_sha256=inputs,old_source_handoff=old['source_handoff_used'],
        source_state_span={k:[float(np.min(getattr(raw['source'],k))),float(np.max(getattr(raw['source'],k)))]
                           for k in ('wc','temp','enthalpy')})


def load_frozen_variable_nh3(folder):
    designfile=STUDY/'results/ress_revision_20261023/full_domain_holdout/physical/cold/independent_lhs_000/design.json'
    d=json.loads(designfile.read_text(encoding='utf-8'))
    row=next(v for v in d['variants'] if v['variant']=='physical_reference')
    template=STUDY/d['case_template'];arrays=STUDY/row['source_arrays']
    assert sha(template)==d['case_template_sha256'] and sha(arrays)==row['source_arrays_sha256']
    raw=json.loads(template.read_text(encoding='utf-8'))
    raw['gas']=GasProperties(**raw['gas']);raw['ambient']=AmbientConditions(**raw['ambient'])
    raw['stability']=StabilityDefaults(**raw['stability'])
    with np.load(arrays) as a:raw['source']=SourceTable(**{k:a[k].copy() for k in a.files})
    case=Case(**raw)
    # Same documented source-resolution policy, generated ONLY inside candidate.
    reference=STUDY/'results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/transport'
    er1source=next(reference.glob('*.er1'))
    _,params=read_er1(er1source)
    params.values['noblpt']=int(np.ceil(case.tend))+20
    er1=folder/'source_formation_1s.er1'
    er1.write_text(''.join(f'{name:<10}{params.values[name]:>10.4g}\n' for name in ER1_FIELDS),encoding='ascii')
    return case,er1,dict(frozen_inputs_sha256={str(p):sha(p) for p in (designfile,template,arrays,er1source)},
        candidate_er1_sha256=sha(er1),source_nobl_points=params.values['noblpt'],
        scope='original variable-state physical source; separate diagnostic, not a matched rectangle comparison',
        source_state_span={k:[float(np.min(getattr(case.source,k))),float(np.max(getattr(case.source,k)))]
                           for k in ('wc','temp','enthalpy')})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=['synthetic','cold_rectangle_peak','cold_physical_variable_state'],required=True)
    parser.add_argument('--suffix',default='')
    parser.add_argument('--reuse-strict-source-cache',action='store_true')
    args=parser.parse_args()
    if '/' in args.suffix or '\\' in args.suffix:raise ValueError('suffix must not be a path')
    folder=CANDIDATE/('finite_cloud_'+args.case+args.suffix)
    folder.mkdir(exist_ok=False)
    started=time.perf_counter()
    if args.case=='synthetic':case,er1,metadata=build_synthetic()
    elif args.case=='cold_rectangle_peak':case,er1,metadata=load_frozen_nh3()
    else:case,er1,metadata=load_frozen_variable_nh3(folder)
    print('Starting source formation',args.case,'primary source record end',case.tend,flush=True)
    if args.reuse_strict_source_cache:
        auditfile=CANDIDATE/('strict_midpoint_'+args.case)/'audit.json'
        cached=json.loads(auditfile.read_text(encoding='utf-8'))
        cache=Path(cached['source_cache']).resolve()
        assert cache.is_relative_to(CANDIDATE.resolve()) and sha(cache)==cached['source_cache_sha256']
        for path,digest in cached['metadata'].get('frozen_inputs_sha256',{}).items():assert sha(Path(path))==digest
        with cache.open('rb') as f:src=pickle.load(f)
        metadata['trusted_source_cache_sha256']=sha(cache)
    else:src=run_source(case,er1=er1,backend='legacy')
    dw=_downwind(src,rebuild_table=False);h=src.handoff();p2=_er2(None)
    p2.values.update(smxp=200.,smxg=500.)
    tr=TransientRun(dw,h,p2,src.vectors,nobs=9,oodist=src.case.oodist,profile_end_time_s=7200.)
    tr.hmrte=src.thermo.hmrte
    domain=continuous_release_domain(tr.kin,src.vectors,h['tend'])
    dump(folder/'source_domain.json',dict(domain=domain,handoff=h,metadata=metadata))
    lo=domain['lower_release_s'];hi=domain['upper_release_s'];span=hi-lo
    probes=[]
    for name,value in [('lower_outside',lo-1.),('lower',lo),('lower_inside',lo+1e-5*span),
                       ('middle',(lo+hi)/2),('upper_inside',hi-1e-5*span),('upper',hi),('upper_outside',hi+1.)]:
        record=dict(name=name,**probe_collection(tr,value));probes.append(record)
        record['independent_contaminant_flux_check']=source_collection_contaminant_integral(tr.kin,tr.v,h['tend'],value)
        dump(folder/'endpoint_probes.json',probes)
        print(args.case,name,record['status'],record['collected_contaminant'],record['failure'],flush=True)
    original_vectors=tr.v
    tr.v=replace(original_vectors,qstr=np.zeros_like(original_vectors.qstr),
        srcwc=np.zeros_like(original_vectors.srcwc),srcwa=np.full_like(original_vectors.srcwa,1/(1+case.ambient.humid)),
        srcen=np.zeros_like(original_vectors.srcen),srcden=np.full_like(original_vectors.srcden,h['rhoa']))
    off_control=probe_collection(tr,(lo+hi)/2)
    off_control['scope']='synthetic zero-flux collection control; not a modified frozen NH3 source arm'
    tr.v=original_vectors
    # Explicit geometric-boundary failure must not prevent inspecting the
    # interior. These profiles deliberately do not pretend to close the edges.
    observers=[];profile_state=[]
    for i,t0 in enumerate(np.linspace(lo+.03*span,hi-.03*span,9)):
        o=ObserverResult(index=i,t0=float(t0),tup=0.,tdown=0.,xup=0.,xdown=0.,erate=0.,b=0.,sz0=0.,cc0=0.)
        state=dict(index=i,t0_s=float(t0))
        try:
            tup,tdown,*_=tr._crossings(float(t0))
            xup=tr.kin.position(tup,t0);xdown=tr.kin.position(tdown,t0)
            o.tup,o.tdown,o.xup,o.xdown=tup,tdown,xup,xdown
            strict=probe_collection(tr,float(t0))
            state['strict_collection_audit']=strict
            if strict['status'] not in ('SOLVED_POSITIVE_COLLECTION','SOLVED_EXACT_ZERO_COLLECTION'):
                raise RuntimeError('collector did not pass strict integration audit')
            with warnings.catch_warnings():
                warnings.simplefilter('error',RuntimeWarning)
                layer,y,rlen=tr._collect(float(t0),tup,tdown,xup,xdown)
            if layer is None or y[2]==0.:
                state['status']='NO_POSITIVE_COLLECTED_LAYER'
            else:
                erate,b,sz0,sy0,cc,rholay=tr._seed_plume(layer,y,rlen,tdown)
                o.erate,o.b,o.sz0,o.cc0=erate,b,sz0,cc
                state['per_observer_humsrc']=float(src.thermo.ambient.humsrc)
                tr._profile(o,erate,b,sz0,sy0,cc,rholay)
                state.update(status=o.profile_termination_reason,row_count=len(o.rows))
        except Exception as error:
            o.failure=f'{type(error).__name__}: {error}';state.update(status='FAILED_PROFILE',failure=o.failure)
        observers.append(o);profile_state.append(state)
    sorter=TimeSort(type('Field',(),dict(observers=observers))(),sigxco=h['sigxco'],sigxp=h['sigxp'],
        sigxmd=h['sigxmd'],sigxfl=False,alpha1=src.alpha+1,gammaf=src.gammaf,
        table=src.thermo.table,gas=case.gas,ambient=case.ambient)
    diagnostics=[]
    for t in (60.,120.,300.,500.,7200.):
        rows=sorter._assemble(t)
        record=dict(time_s=t,raw_observer_count=len(rows),authoritative_status='UNRESOLVED_FINITE_CLOUD_EDGES')
        if len(rows)>=3:
            try:
                record['partial_receptor_diagnostic']=source_kernel_receptor_diagnostic(rows,[100.,200.,500.],
                    sigxco=h['sigxco'],sigxp=h['sigxp'],alpha1=src.alpha+1,height_m=1.5,
                    sigxmd=h['sigxmd'],
                    mw_kg_kmol=case.gas.mw,reference_temperature_k=case.ambient.tamb,
                    reference_pressure_pa=case.ambient.pamb*101325.)
            except ValueError as error:record['failure']=str(error)
        np.save(folder/f'raw_snapshot_{int(t)}.npy',rows)
        diagnostics.append(record)
    endpoints=[p for p in probes if p['name'] in ('lower','upper')]
    result=dict(schema='degadisx/source-boundary-tail-experiment/2026-10-23',case=args.case,
        source_domain=domain,source_handoff=h,metadata=metadata,endpoint_collection_probes=probes,
        native_synthetic_zero_flux_control=off_control,
        interior_profile_states=profile_state,receptor_partial_diagnostics=diagnostics,
        source_formation_succeeded=True,endpoint_zero_solved=all(p['status']=='SOLVED_EXACT_ZERO_COLLECTION' for p in endpoints),
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False,
        unknown_values_replaced_with_zero=False,elapsed_s=time.perf_counter()-started,
        experimental_policy_sha256=sha(CANDIDATE/'experimental/finite_cloud_support.py'),
        driver_sha256=sha(Path(__file__)))
    dump(folder/'audit.json',result)
    print('Finished',args.case,'seconds',round(result['elapsed_s'],2),'boundary certified False',flush=True)


if __name__=='__main__':main()
