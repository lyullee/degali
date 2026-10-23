"""Explicitly selected/all observer profile audit from locked source caches."""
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
from verify_degadis_tail_candidate import TARGET,sha,write_json


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',choices=['cold_rectangle_peak','cold_physical_variable_state'],required=True)
    p.add_argument('--indices',default='0,1,2')
    p.add_argument('--all',action='store_true',help='Explicitly opt into every transport profile; potentially expensive')
    p.add_argument('--horizon',type=float)
    p.add_argument('--tag',default='selected_cutoff')
    args=p.parse_args()
    if Path(args.tag).name!=args.tag or args.tag in ('.','..'):raise ValueError('tag must be single name')
    sys.path.insert(0,str(TARGET/'strict_profile_pkg'))
    import degadisx.core.transient as native
    from degadisx.run import _downwind,_er2
    r=json.loads((TARGET/('all_collectors_'+args.case+'_verified')/'audit.json').read_text(encoding='utf-8'))
    cacheinfo=json.loads((TARGET/('strict_midpoint_'+args.case)/'audit.json').read_text(encoding='utf-8'))
    cache=Path(cacheinfo['source_cache']).resolve()
    assert cache.is_relative_to(TARGET.resolve()) and sha(cache)==r['input_cache_sha256']
    for f,digest in cacheinfo['metadata'].get('frozen_inputs_sha256',{}).items():assert sha(Path(f))==digest
    with cache.open('rb') as f:src=pickle.load(f)
    grid=np.load(TARGET/('all_collectors_'+args.case+'_verified')/'all_release_times.npy')
    indices=np.arange(len(grid),dtype=int) if args.all else np.array(sorted(set(map(int,args.indices.split(',')))))
    if len(indices)<3 or np.any(indices<0) or np.any(indices>=len(grid)):raise ValueError('at least 3 valid indices needed')
    folder=TARGET/('profile_audit_'+args.case+'_'+args.tag);folder.mkdir(exist_ok=False)
    h=src.handoff();params=_er2(None)
    tr=native.TransientRun(_downwind(src,rebuild_table=False),h,params,src.vectors,oodist=src.case.oodist,
        strict_collection=True,strict_profile=True,profile_end_time_s=args.horizon)
    tr.hmrte=src.thermo.hmrte
    start=time.perf_counter();field=tr.run(observer_release_times=grid[indices])
    records=[]
    for original_index,o in zip(indices,field.observers):
        records.append(dict(grid_index=int(original_index),t0_s=o.t0,failure=o.failure,
            collection_audit=o.collection_audit,profile_audit=o.profile_audit,
            termination=o.profile_termination_reason,row_count=len(o.rows)))
    result=dict(schema='degadisx/selected-or-full-profile-audit/2026-10-23',case=args.case,
        source_cache_sha256=sha(cache),source_handoff=h,selected_indices=indices.tolist(),
        full_production_grid_audited=bool(args.all),production_grid_count=len(grid),profile_count=len(records),
        observer_records=records,profile_horizon_s=args.horizon,
        profile_completion_gate=all(not o['failure'] and o['profile_audit'] is not None
            and o['profile_audit']['status']=='NUMERICALLY_COMPLETED' for o in records),
        finite_cloud_boundary_certified=False,nh3_tail_qualified=False,assessment_7200_approved=False,
        elapsed_s=time.perf_counter()-start,driver_sha256=sha(Path(__file__)),
        candidate_transient_sha256=sha(Path(native.__file__)))
    write_json(folder/'audit.json',result)
    print(args.case,'audited',len(records),'profiles, gate',result['profile_completion_gate'],flush=True)


if __name__=='__main__':main()
