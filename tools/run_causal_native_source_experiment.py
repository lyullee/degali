"""Native dense source finite-clock experiments; separate from running vendor."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from verify_degadis_tail_candidate import STUDY,TARGET,hashes,sha,write_json
NEW=STUDY/'results/ress_revision_20261023/causal_native_source_candidate'
sys.path.insert(0,str(NEW))
from causal_native_source import CausalNativeSource,CausalSourceFailure
from degadisx.io.inp import Case,SourceTable
from degadisx.core.thermo import GasProperties,AmbientConditions
from degadisx.core.atmosphere import StabilityDefaults


def load_case(variable=False):
    if variable:
        path=STUDY/'results/ress_revision_20261023/full_domain_holdout/physical/cold/independent_lhs_000/design.json'
        d=json.loads(path.read_text(encoding='utf-8'));row=next(v for v in d['variants'] if v['variant']=='physical_reference')
    else:
        path=STUDY/'results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/design.json'
        d=json.loads(path.read_text(encoding='utf-8'));row=d['variants'][0]
    template=STUDY/d['case_template'];arrays=STUDY/row['source_arrays']
    assert sha(template)==d['case_template_sha256'] and sha(arrays)==row['source_arrays_sha256']
    raw=json.loads(template.read_text(encoding='utf-8'))
    raw.update(gas=GasProperties(**raw['gas']),ambient=AmbientConditions(**raw['ambient']),stability=StabilityDefaults(**raw['stability']))
    with np.load(arrays) as z:raw['source']=SourceTable(**{k:z[k].copy() for k in z.files})
    er1=next((STUDY/'results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak/transport').glob('*.er1'))
    return Case(**raw),er1,{str(p):sha(p) for p in (path,template,arrays,er1)}


def serialize(snapshot):
    return {k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in snapshot.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--tag',default='probe')
    p.add_argument('--until',type=float,default=10.);p.add_argument('--step',type=float,default=.1)
    p.add_argument('--variable',action='store_true');args=p.parse_args()
    if Path(args.tag).name!=args.tag:raise ValueError('single directory name required')
    out=NEW/args.tag;out.mkdir(exist_ok=False)
    case,er1,inputs=load_case(args.variable);start=time.perf_counter()
    try:
        run=CausalNativeSource(case,er1=er1,max_step_s=args.step)
        result=serialize(run.advance(args.until));status='SOURCE_PREFIX_COMPLETED_NOT_FULL_TRANSPORT'
        np.save(out/'raw_records.npy',result.pop('raw_records'))
        write_json(out/'handoffs.json',run.handoffs)
    except CausalSourceFailure as exc:
        result=dict(failure=exc.audit,snapshot=serialize(run.snapshot()));status='FAILED_CAUSAL_SOURCE_PREFIX'
        np.save(out/'raw_records.npy',run.snapshot()['raw_records'])
    write_json(out/'audit.json',dict(status=status,variable_state=args.variable,requested_until_s=args.until,
        max_step_s=args.step,result=result,elapsed_s=time.perf_counter()-start,input_hashes=inputs,
        model_sha256=sha(NEW/'causal_native_source.py'),blanket_sha256=sha(NEW/'degadisx_pkg/degadisx/core/blanket.py'),
        driver_sha256=sha(Path(__file__)),full_dense_transport_qualified=False))
    print(status,'runtime',time.perf_counter()-start,flush=True)
    if 'failure' in result:print(result['failure'],flush=True)
    else:print('STATE',result['state'],'RESIDUAL',result['balance_residual'],flush=True)


if __name__=='__main__':main()
