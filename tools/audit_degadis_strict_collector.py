"""Audit representative native midpoint collectors without changing active code."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import pickle
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from probe_degadis_finite_cloud_candidate import (
    CANDIDATE,build_synthetic,load_frozen_nh3,load_frozen_variable_nh3,run_source,
    _downwind,_er2,TransientRun,dump,sha,
)
from finite_cloud_support import probe_collection,source_collection_contaminant_integral
from degadisx.core.observer import release_times


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=['synthetic','cold_rectangle_peak','cold_physical_variable_state'],required=True)
    p.add_argument('--suffix',default='')
    p.add_argument('--reuse-source-cache',action='store_true')
    args=p.parse_args()
    if '/' in args.suffix or '\\' in args.suffix:raise ValueError('suffix is not a path')
    folder=CANDIDATE/('strict_midpoint_'+args.case+args.suffix);folder.mkdir(exist_ok=False)
    start=time.perf_counter()
    if args.case=='synthetic':case,er1,metadata=build_synthetic()
    elif args.case=='cold_rectangle_peak':case,er1,metadata=load_frozen_nh3()
    else:case,er1,metadata=load_frozen_variable_nh3(folder)
    dump(folder/'progress.json',dict(stage='SOURCE_FORMATION_STARTED',finite_window_approved=False))
    print('Starting source',args.case,flush=True)
    if args.reuse_source_cache:
        cached=json.loads((CANDIDATE/('strict_midpoint_'+args.case)/'audit.json').read_text(encoding='utf-8'))
        old_cache=Path(cached['source_cache']).resolve()
        assert old_cache.is_relative_to(CANDIDATE.resolve()) and sha(old_cache)==cached['source_cache_sha256']
        for path,digest in cached['metadata'].get('frozen_inputs_sha256',{}).items():assert sha(Path(path))==digest
        with old_cache.open('rb') as f:src=pickle.load(f)
        metadata['reused_source_cache_sha256']=sha(old_cache)
    else:src=run_source(case,er1=er1,backend='legacy')
    # Trusted local experiment cache, never load an untrusted pickle. This
    # avoids rerunning a long source stage in later isolated diagnostics.
    cache=folder/'trusted_source_fixture.pkl'
    with cache.open('wb') as f:pickle.dump(src,f)
    h=src.handoff();dw=_downwind(src,rebuild_table=False)
    tr=TransientRun(dw,h,_er2(None),src.vectors,nobs=30,oodist=case.oodist)
    tr.hmrte=src.thermo.hmrte
    anchors=release_times(tr.kin,src.vectors,h['tend'],2);half=(anchors[1]-anchors[0])/2
    lo,hi=anchors[0]-half,anchors[1]+half
    def centres(left,right,step,anchor):
        if right<=left:return np.array([])
        first=int(np.ceil((left-anchor)/step-.5));last=int(np.ceil((right-anchor)/step-.5))
        return anchor+(np.arange(first,last,dtype=float)+.5)*step
    # The production ObserverClock early=1 s, late=5 s, switch=600 s.
    grid=np.r_[centres(lo,min(hi,600.),1.,0.),centres(max(lo,600.),hi,5.,600.)]
    indices=sorted(set([0,1,2,len(grid)-3,len(grid)-2,len(grid)-1]+
                       [int(round((len(grid)-1)*f)) for f in np.linspace(0,1,17)]))
    indices=[i for i in indices if 0<=i<len(grid)]
    records=[]
    for i in indices:
        result=probe_collection(tr,float(grid[i]))
        ref=source_collection_contaminant_integral(tr.kin,tr.v,h['tend'],float(grid[i]))
        r=dict(production_grid_index=i,**result,independent_rhs=ref)
        reference=ref['contaminant_rhs_integral']
        if result['collected_contaminant'] is not None and reference>0:
            r['relative_rhs_plus_seed_residual']=(result['collected_contaminant']-reference-result['native_initial_seed'])/reference
        records.append(r)
        dump(folder/'checkpoint.json',dict(stage='REPRESENTATIVE_COLLECTION_AUDIT',records=records))
        print(args.case,'index',i,'of',len(grid),'status',r['status'],flush=True)
    counts={status:sum(r['status']==status for r in records) for status in sorted({r['status'] for r in records})}
    result=dict(schema='degadisx/strict-representative-midpoint-collector/2026-10-23',case=args.case,
        grid_policy='production ObserverClock early 1 s / late 5 s / switch 600 s',
        full_grid_size=len(grid),representative_grid_indices=indices,status_counts=counts,records=records,
        source_handoff=h,metadata=metadata,source_cache=str(cache),source_cache_sha256=sha(cache),
        all_midpoint_observers_audited=False,complete_stored_campaign_audited=False,
        ihlf_check_scope='collector only; source/dense/Gaussian stages not newly qualified',
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False,
        elapsed_s=time.perf_counter()-start,policy_sha256=sha(CANDIDATE/'experimental/finite_cloud_support.py'),
        driver_sha256=sha(Path(__file__)))
    dump(folder/'audit.json',result);dump(folder/'progress.json',dict(stage='REPRESENTATIVE_AUDIT_COMPLETE',status_counts=counts,finite_window_approved=False))
    print('COMPLETE',args.case,counts,flush=True)


if __name__=='__main__':main()
