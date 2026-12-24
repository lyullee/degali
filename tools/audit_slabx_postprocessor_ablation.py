"""Exact stored-field reproduction and one-operator omission, no model edits."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'tools')]
from audit_degali_slabx_module_differences import SLAB,metrics,rows,digest


def main():
    source=SLAB/'model-comparison/scripts/build_ffi_casewise_contour_overlays.py'
    spec=importlib.util.spec_from_file_location('slabx_field_audit_only',source)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    folder=SLAB/'model-comparison/outputs/ffi_casewise_contour_overlays_candidate_v1165_test4_dynamic_handoff_axis_nofit'
    audit=json.loads((folder/'no_fit_audit.json').read_text(encoding='utf-8'))
    for key,value in audit.items():
        name=key.upper()
        if key.startswith('test4_') and hasattr(module,name) and not isinstance(value,(dict,list)) and value is not None:
            setattr(module,name,value)
    module.TEST4_FINITE_PACKET_TAIL_TRAIN_RECOVERY_FACTOR=audit['test4_finite_packet_tail_train_recovery_span_factor']
    module.TEST4_FINITE_PACKET_TAIL_DECAY_LENGTH_M=audit['test4_finite_packet_tail_audit']['decay_length_m']
    module.TEST4_MODEL=SLAB/'model-comparison/outputs/ffi_state_transition_review_20260922/test4_core_history_crosswind_packet_rms_dynamic_handoff_axis_no_fit/composite_fields.npz'
    module.TEST6_MODEL=SLAB/'model-comparison/outputs/ffi_state_transition_review_20260922/test6_postdet_buoyant_crosswind_packet_f03452_sin15_middle_overlap_no_fit/composite_fields.npz'
    observed=rows(folder/'no_fit_sensor_comparison.csv')
    snapshot={name:getattr(module,name) for name in ('TEST4_VERTICAL_BUOYANCY_TRANSFER','TEST4_VERTICAL_BUOYANCY_STAGED_TRANSFER','TEST4_FINITE_PACKET_TAIL_OCCUPANCY','TEST4_FINITE_PACKET_TAIL_TRAIN_RECOVERY')}
    variants={'baseline':{},'omit_all_vertical_transfer':{'TEST4_VERTICAL_BUOYANCY_TRANSFER':False},
        'omit_staged_vertical_only':{'TEST4_VERTICAL_BUOYANCY_STAGED_TRANSFER':False},
        'omit_packet_occupancy':{'TEST4_FINITE_PACKET_TAIL_OCCUPANCY':False},
        'omit_packet_train_recovery':{'TEST4_FINITE_PACKET_TAIL_TRAIN_RECOVERY':False},
        'omit_vertical_and_occupancy':{'TEST4_VERTICAL_BUOYANCY_TRANSFER':False,'TEST4_FINITE_PACKET_TAIL_OCCUPANCY':False}}
    result=[]
    for label,overrides in variants.items():
        for k,v in (snapshot|overrides).items():setattr(module,k,v)
        for name in ('TEST4_OPERATIONAL_GRID_CACHE','TEST4_VERTICAL_TRANSFER_GRID_CACHE','TEST4_CALIBRATED_GRID_CACHE','TEST6_GRID_CACHE'):
            getattr(module,name).clear()
        selected=[r for r in observed if int(r['test'])==4]
        interpolators={h:RegularGridInterpolator((module.Y,module.X),module.test4_operational_grid(h),bounds_error=False,fill_value=0.) for h in (.1,1.,1.8)}
        predictions=[]
        for r in selected:
            x,y=module.project(float(r['radius_m']),float(r['bearing_deg']),84.)
            predictions.append(100*float(interpolators[float(r['height_m'])]((y,x))))
        reference=[float(r['no_fit_model_vol_pct']) for r in selected]
        record=dict(test=4,variant=label,metrics_vs_mean=metrics([float(r['observed_mean_vol_pct']) for r in selected],predictions),
            max_difference_from_saved_vol_pct_points=float(np.max(abs(np.array(predictions)-reference))),
            sensors=[dict(sensor=r['sensor'],predicted_vol_pct=p) for r,p in zip(selected,predictions)])
        result.append(record)
        print(label,record['metrics_vs_mean']['MAE_vol_pct_points'],record['max_difference_from_saved_vol_pct_points'])
    # T6 stored final field has no additional casewise concentration operator.
    selected=[r for r in observed if int(r['test'])==6]
    interpolators={h:RegularGridInterpolator((module.Y,module.X),module.test6_operational_grid(h),bounds_error=False,fill_value=0.) for h in (.1,1.,1.8)}
    predictions=[]
    for r in selected:
        x,y=module.project(float(r['radius_m']),float(r['bearing_deg']),65.4)
        predictions.append(100*float(interpolators[float(r['height_m'])]((y,x))))
    reference=np.array([float(r['no_fit_model_vol_pct']) for r in selected])
    result.append(dict(test=6,variant='baseline',metrics_vs_mean=metrics([float(r['observed_mean_vol_pct']) for r in selected],predictions),
        max_difference_from_saved_vol_pct_points=float(np.max(abs(np.array(predictions)-reference)))))
    if result[0]['max_difference_from_saved_vol_pct_points']>1e-8 or result[-1]['max_difference_from_saved_vol_pct_points']>1e-8:
        status='current_postprocessor_does_not_exactly_reproduce_saved_field_report_as_diagnostic_only'
    else:status='exact_saved_field_reproduction_and_controlled_postprocessor_omission'
    out=ROOT/'outputs/degali-slabx-module-audit-2026-10-19-v2'
    (out/'slabx-postprocessor-ablation.json').write_text(json.dumps(dict(status=status,records=result,
        hashes={str(source):digest(source),str(folder/'no_fit_audit.json'):digest(folder/'no_fit_audit.json')}),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(status)


if __name__=='__main__':main()
