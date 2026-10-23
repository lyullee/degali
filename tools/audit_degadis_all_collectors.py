"""Full production-grid collection-only replay using frozen source caches."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import pickle
import sys
import time
import warnings

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
CANDIDATE=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def dump(path,value):path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=['cold_rectangle_peak','cold_physical_variable_state'],required=True)
    p.add_argument('--suffix',default='')
    args=p.parse_args()
    sys.path[:0]=[str(CANDIDATE/'strict_collector_pkg'),str(CANDIDATE/'experimental')]
    import degadisx.core.transient as native
    from degadisx.run import _downwind,_er2
    from degadisx.core.observer import release_times
    from finite_cloud_support import probe_collection
    assert Path(native.__file__).resolve().is_relative_to((CANDIDATE/'strict_collector_pkg').resolve())
    if '/' in args.suffix or '\\' in args.suffix:raise ValueError('suffix is not a path')
    folder=CANDIDATE/('all_collectors_'+args.case+args.suffix);folder.mkdir(exist_ok=False)
    audit=json.loads((CANDIDATE/('strict_midpoint_'+args.case)/'audit.json').read_text(encoding='utf-8'))
    cache=Path(audit['source_cache']).resolve()
    assert cache.is_relative_to(CANDIDATE.resolve()) and sha(cache)==audit['source_cache_sha256']
    for path,digest in audit['metadata'].get('frozen_inputs_sha256',{}).items():assert sha(Path(path))==digest
    with cache.open('rb') as f:src=pickle.load(f)
    h=src.handoff();tr=native.TransientRun(_downwind(src,rebuild_table=False),h,_er2(None),src.vectors,
        nobs=30,oodist=src.case.oodist,strict_collection=True)
    tr.hmrte=src.thermo.hmrte
    anchors=release_times(tr.kin,src.vectors,h['tend'],2);half=(anchors[1]-anchors[0])/2
    lo,hi=anchors[0]-half,anchors[1]+half
    def centres(left,right,step,anchor):
        if right<=left:return np.array([])
        first=int(np.ceil((left-anchor)/step-.5));last=int(np.ceil((right-anchor)/step-.5))
        return anchor+(np.arange(first,last,dtype=float)+.5)*step
    grid=np.r_[centres(lo,min(hi,600.),1.,0.),centres(max(lo,600.),hi,5.,600.)]
    np.save(folder/'all_release_times.npy',grid)
    start=time.perf_counter();records=[]
    with (folder/'per_observer.jsonl').open('x',encoding='utf-8') as log:
        for i,t0 in enumerate(grid):
            tr.last_collection_audit=None
            payload=[]
            result=probe_collection(tr,float(t0),payload_sink=lambda *v:payload.append(v))
            result.update(index=i,strict_vendor_audit=tr.last_collection_audit)
            # Preserve the native sequential seed/table update after successful
            # collection, but do NOT claim to have replayed PSS/SSG transport.
            if result['status']=='SOLVED_POSITIVE_COLLECTION':
                layer,y,rlen=payload[0]
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',RuntimeWarning)
                        state=tr._seed_plume(layer,y,rlen,result['tdown_s'])
                    if not np.all(np.isfinite(state)):raise ValueError('nonfinite seeded plume')
                    result['plume_seed_status']='FINITE_STATE_RETURNED'
                except Exception as error:
                    result['plume_seed_status']='FAILED_SEED'
                    result['plume_seed_failure']=f'{type(error).__name__}: {error}'
            records.append(result)
            log.write(json.dumps(result,ensure_ascii=False,allow_nan=False)+'\n')
            if i%100==0 or i==len(grid)-1:
                log.flush();dump(folder/'progress.json',dict(completed=i+1,total=len(grid),
                    finite_window_approved=False,elapsed_s=time.perf_counter()-start))
                print(args.case,i+1,'/',len(grid),flush=True)
    counts={k:sum(r['status']==k for r in records) for k in sorted({r['status'] for r in records})}
    failed_seed=sum(r.get('plume_seed_status')=='FAILED_SEED' for r in records)
    result=dict(schema='degadisx/all-grid-collection-audit/2026-10-23',case=args.case,
        input_cache_sha256=sha(cache),frozen_source_metadata=audit['metadata'],source_handoff=h,
        all_collection_observers_audited=len(records)==len(grid),observer_count=len(grid),
        status_counts=counts,plume_seed_failures=failed_seed,
        collection_completion_gate=all(r['status'] in ('SOLVED_POSITIVE_COLLECTION','SOLVED_EXACT_ZERO_COLLECTION') for r in records),
        per_observer_file='per_observer.jsonl',per_observer_sha256=sha(folder/'per_observer.jsonl'),
        transport_profiles_replayed=False,full_stored_campaign_numerical_success_approved=False,
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False,
        policy_sha256=sha(CANDIDATE/'experimental/finite_cloud_support.py'),
        strict_vendor_transient_sha256=sha(Path(native.__file__)),driver_sha256=sha(Path(__file__)),
        elapsed_s=time.perf_counter()-start)
    dump(folder/'audit.json',result)
    print('COMPLETE',args.case,counts,'seed failures',failed_seed,flush=True)


if __name__=='__main__':main()
