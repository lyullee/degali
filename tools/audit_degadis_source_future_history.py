"""Same primary prefix, changed future: source/kinematics dependence diagnostic."""
from __future__ import annotations
from copy import deepcopy
import argparse
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from verify_degadis_tail_candidate import STUDY,TARGET,hashes,sha,write_json,worker
NEW=STUDY/'results/ress_revision_20261023/strict_source_candidate'
sys.path.insert(0,str(NEW/'degadisx_pkg'))
import degadisx.run as api
from degadisx.core.observer import ObserverKinematics


class CapturedCase(Exception):pass


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--log-name',default='future_history_verified')
    args=parser.parse_args()
    if Path(args.log_name).name!=args.log_name:raise ValueError('single folder name required')
    out=NEW/args.log_name;out.mkdir(exist_ok=False)
    protected={str(p):hashes(p) for p in (NEW/'degadisx_pkg',TARGET/'strict_profile_pkg',STUDY/'vendor',STUDY/'src')}
    results=[]
    original=api.run_transient
    for future in (.2,.8):
        def capture(case,**kwargs):
            case=deepcopy(case)
            case.source.time[:]=[0.,1.,10.,20.,21.,22.]
            case.source.rate[:]=[.2,.2,.2,future,0.,0.]
            src=api.run_source(case,strict_source=True)
            h=src.handoff();kin=ObserverKinematics(alpha=src.alpha,aleph=h['aleph'],rmax=h['rmax'])
            times=np.linspace(0.,10.,21)
            record=dict(future_rate_kg_s=future,source_input_time_s=case.source.time.tolist(),
                source_input_rate_kg_s=case.source.rate.tolist(),common_prefix_times_s=times.tolist(),
                common_prefix_primary_rate_kg_s=[case.source.rate_at(t) for t in times],
                handoff=h,source_audit=src.source_audit,
                raw_prefix_records=src.raw_records[src.raw_records[:,0]<=10.].tolist(),
                compressed_qstr_prefix=[src.vectors.qstr_at(t) for t in times],
                kinematics_fixed_t0_zero_positions_m={str(t):kin.position(t,0.) for t in (1.,5.,10.)})
            results.append(record)
            raise CapturedCase
        api.run_transient=capture
        try:worker(NEW/'degadisx_pkg',out/'unused.json','default_explicit')
        except CapturedCase:pass
        finally:api.run_transient=original
    a,b=results
    assert a['common_prefix_primary_rate_kg_s']==b['common_prefix_primary_rate_kg_s']
    assert a['kinematics_fixed_t0_zero_positions_m']!=b['kinematics_fixed_t0_zero_positions_m']
    invalid=[]
    for value in (1,'yes',None):
        for function in (api.run_source,api.run_transient):
            try:function(None,strict_source=value)
            except ValueError as exc:
                assert 'strict_source' in str(exc);invalid.append(dict(function=function.__name__,value=repr(value)))
            else:raise AssertionError('invalid strict_source accepted')
    assert all(hashes(Path(p))==v for p,v in protected.items())
    write_json(out/'manifest.json',dict(status='FUTURE_SOURCE_DEPENDENCE_DEMONSTRATED_IN_MANUFACTURED_CASE',
        case='manufactured finite SF6, not dense NH3 validation',records=results,
        primary_prefix_through_10s_identical=True,
        raw_prefix_records_identical=a['raw_prefix_records']==b['raw_prefix_records'],
        compressed_qstr_prefix_identical=a['compressed_qstr_prefix']==b['compressed_qstr_prefix'],
        fixed_t0_early_kinematics_identical=False,invalid_option_rejections=invalid,
        future_history_dependence_resolved=False,protected_source_hashes=protected,
        protected_sources_unchanged=True,driver_sha256=sha(Path(__file__))))
    print('PASS: shared primary prefix; future changes alter global kinematics')
    for r in results:print(r['future_rate_kg_s'],r['handoff']['aleph'],r['kinematics_fixed_t0_zero_positions_m'])


if __name__=='__main__':main()
