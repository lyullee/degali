"""Positive-distance endpoint limits; no epsilon denominator or risk approval."""
from __future__ import annotations

import argparse
from copy import deepcopy
import json
from pathlib import Path
import sys
import warnings

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from probe_degadis_finite_cloud_candidate import (
    CANDIDATE,build_synthetic,load_frozen_nh3,run_source,_downwind,_er2,TransientRun,dump,sha,
)
from finite_cloud_support import (
    continuous_release_domain,probe_collection,source_collection_contaminant_integral,source_release_band_inventory,
)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=['synthetic','cold_rectangle_peak'],required=True)
    parser.add_argument('--suffix',default='')
    args=parser.parse_args()
    if '/' in args.suffix or '\\' in args.suffix:raise ValueError('suffix is not a path')
    folder=CANDIDATE/('endpoint_limit_'+args.case+args.suffix);folder.mkdir(exist_ok=False)
    case,er1,metadata=build_synthetic() if args.case=='synthetic' else load_frozen_nh3()
    src=run_source(case,er1=er1,backend='legacy');dw=_downwind(src,rebuild_table=False);h=src.handoff()
    tr=TransientRun(dw,h,_er2(None),src.vectors,nobs=9,oodist=src.case.oodist)
    tr.hmrte=src.thermo.hmrte
    domain=continuous_release_domain(tr.kin,tr.v,h['tend'])
    lo,hi=domain['lower_release_s'],domain['upper_release_s'];span=hi-lo
    records=[];inventories=[]
    # Approach limits from strictly INSIDE the source domain; never add an
    # epsilon to mass, width, concentration or a singular denominator.
    for relative in (1e-2,1e-3,1e-4,1e-5,1e-6,1e-7):
        delta=span*relative
        lower=source_release_band_inventory(tr.kin,tr.v,h['tend'],lo,lo+delta)
        upper=source_release_band_inventory(tr.kin,tr.v,h['tend'],hi-delta,hi)
        inventories.append(dict(relative_release_band=relative,band_width_s=delta,
            lower=lower,upper=upper,
            summed_model_source_mass_upper_bound_kg=lower['conservative_source_band_mass_upper_bound_kg']+upper['conservative_source_band_mass_upper_bound_kg'],
            native_seed_band_upper_bound_kg={str(seed):float(4*seed*np.max(tr.v.qstr)*tr.kin.rmax**2*delta) for seed in (1e-5,1e-7)},
            seed_bound_condition='valid crossings inside +/-Rmax, 0<=rlen<=2Rmax; invalid native crossings are NOT certified'))
        for edge,t0 in (('lower',lo+delta),('upper',hi-delta)):
            independent=source_collection_contaminant_integral(tr.kin,tr.v,h['tend'],t0)
            for mode in ('legacy_controls','tight_integration','tight_integration_small_seed'):
                run=deepcopy(tr)
                if mode!='legacy_controls':
                    # These are integration/root tolerances relative to the
                    # chosen positive interval, not hidden physical mass.
                    run.er2.values.update(erro=3e-6,ertupf=min(1e-8,delta/1000),
                        ertdnf=min(1e-8,delta/1000),stpo=min(.05,delta/32))
                if mode=='tight_integration_small_seed':run.er2.values['sz0er']=1e-7
                result=probe_collection(run,t0)
                record=dict(edge=edge,relative_release_band=relative,delta_s=delta,mode=mode,
                            numerical_settings=run.er2.values,independent_rhs=independent,collection=result)
                if result['status']=='SOLVED_POSITIVE_COLLECTION':
                    reference=independent['contaminant_rhs_integral'];seed=result['native_initial_seed']
                    record['collection_minus_rhs_minus_seed']=result['collected_contaminant']-reference-seed
                    record['seed_fraction_of_rhs']=seed/reference if reference>0 else None
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter('error',RuntimeWarning)
                            tup,tdown,*_=run._crossings(t0)
                            layer,y,rlen=run._collect(t0,tup,tdown,run.kin.position(tup,t0),run.kin.position(tdown,t0))
                            state=run._seed_plume(layer,y,rlen,tdown)
                        if not np.all(np.isfinite(state)):raise ValueError('nonfinite source state')
                        record['seeded_plume_state']={k:float(v) for k,v in zip(('erate_kg_s','b_m','sz0_m','sy0_m','cc_kg_m3','rholay_kg_m3'),state)}
                    except Exception as error:
                        record['seeded_plume_failure']=f'{type(error).__name__}: {error}'
                records.append(record)
        dump(folder/'checkpoint.json',dict(records=records,edge_inventories=inventories))
        print(args.case,'positive delta',delta,'edge source mass upper bound',inventories[-1]['summed_model_source_mass_upper_bound_kg'],flush=True)
    result=dict(schema='degadisx/endpoint-limit-research/2026-10-23',case=args.case,
        domain=domain,source_handoff=h,frozen_input_metadata=metadata,
        records=records,edge_inventories=inventories,
        inventory_identity='integral(2*CRATE_RHS(t0),dt0) = integral(qstr(t)*pi*radg(t)^2,dt)',
        crate_unit='kg/s; source-band inventory unit kg',
        denominator_epsilon_added=False,exact_endpoint_failed_records_replaced_with_zero=False,
        bound_scope='model secondary-source inventory only; excludes native seed and initial discrete inventory',
        concentration_or_toxic_load_upper_bound=False,finite_cloud_boundary_certified=False,
        nh3_tail_qualified=False,assessment_7200_approved=False,
        policy_sha256=sha(CANDIDATE/'experimental/finite_cloud_support.py'),driver_sha256=sha(Path(__file__)))
    dump(folder/'audit.json',result)
    print('COMPLETE',args.case,len(records),'collection probes; no full cloud certificate',flush=True)


if __name__=='__main__':main()
