"""Inspect archived field operators without changing or fitting a solver."""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'tools')]
from audit_degali_slabx_module_differences import metrics,digest,SLAB
from degali.validation.spadeadam import load

BASE=SLAB/'model-comparison/outputs/ffi_state_transition_review_20260922'


def resolve(value):
    path=Path(value)
    options=[path,SLAB/path,SLAB.parent/path,BASE/path.parent.name/path.name]
    return next((p for p in options if p.is_file()),None)


def paths(value):
    if isinstance(value,str) and value.endswith('.npz'):
        p=resolve(value)
        if p is not None:yield p
    elif isinstance(value,dict):
        for v in value.values():yield from paths(v)
    elif isinstance(value,list):
        for v in value:yield from paths(v)


def sample(path,test):
    trial=next(t for t in load() if t.test==test)
    with np.load(path) as z:
        if not all(k in z.files for k in ('x','y','z_0p1','z_1p0','z_1p8')):return None
        records=[]
        for r in trial.readings:
            if r.over_range:continue
            key={.1:'z_0p1',1.:'z_1p0',1.8:'z_1p8'}[r.height]
            interp=RegularGridInterpolator((z['y'],z['x']),z[key],bounds_error=False,fill_value=0.)
            angle=math.radians(r.bearing)
            p=100*float(interp((-r.radius*math.cos(angle),r.radius*math.sin(angle))))
            records.append(dict(sensor=r.sensor,observed_mean_vol_pct=r.mean,predicted_vol_pct=p))
        return dict(metrics_vs_mean=metrics([r['observed_mean_vol_pct'] for r in records],[r['predicted_vol_pct'] for r in records]),
                    sensors=records,spatial_operator='one interpolation on stored east and minus-north grid; no casewise postprocessors')


def main():
    result=[]
    for test,name in ((4,'test4_core_history_crosswind_packet_rms_dynamic_handoff_axis_no_fit'),
                      (6,'test6_postdet_buoyant_crosswind_packet_f03452_sin15_middle_overlap_no_fit')):
        queue=[(BASE/name/'composite_fields.npz',0)];seen=set()
        while queue:
            path,depth=queue.pop(0)
            if path in seen or depth>9:continue
            seen.add(path)
            provenance=path.parent/'provenance.json'
            d=json.loads(provenance.read_text(encoding='utf-8')) if provenance.exists() else {}
            record=dict(test=test,depth=depth,path=str(path),sha256=digest(path),provenance=d)
            score=sample(path,test)
            if score is not None:record.update(score)
            result.append(record)
            for p in paths(d):queue.append((p,depth+1))
    out=ROOT/'outputs/degali-slabx-module-audit-2026-10-19-v2'
    (out/'slabx-field-chain.json').write_text(json.dumps(dict(
        status='archived_model_chain_diagnostic_not_a_controlled_ablation',records=result),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    for r in result:
        print(r['test'],r['depth'],Path(r['path']).parent.name,round(r.get('metrics_vs_mean',{}).get('MAE_vol_pct_points',-1),6))


if __name__=='__main__':main()
