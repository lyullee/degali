"""Frozen-input diagnostic variants, not calibration or production changes."""
from __future__ import annotations

from dataclasses import asdict, replace
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from numpy.polynomial.hermite import hermgauss

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'tools')]
from audit_degali_slabx_module_differences import metrics, digest
from audit_lh2_paper_baseline import _source_coordinates
from degali.validation import nearfield,spadeadam


def run():
    result=[]
    for trial in spadeadam.load():
        if trial.test not in (4,6): continue
        base=dict(rate=trial.rate,diameter=trial.orifice,wind=trial.wind_low,height=.5,
            ambient_temperature=277.15,relative_humidity=90.,storage_pressure_barg=trial.line_pressure,
            roughness=.001,wind_reference_height=10.,corrections=True,ground_effect=False)
        variants={
            'baseline':{},'high_mast_wind_only':dict(wind=trial.wind_high),
            'roughness_0p03_only':dict(roughness=.03),'RH_zero_only':dict(relative_humidity=0.),
            'ambient_276p45_only':dict(ambient_temperature=276.45),
            'ground_contact_only':dict(ground_effect=True),
            'ground_contact_and_layer_entrainment':dict(ground_effect=True,ground_layer_entrainment=True),
            'slabx_meteorology_bundle':dict(wind=trial.wind_high,roughness=.03,ambient_temperature=276.45,relative_humidity=0.),
            'slabx_meteorology_plus_ground':dict(wind=trial.wind_high,roughness=.03,ambient_temperature=276.45,relative_humidity=0.,ground_effect=True),
        }
        readings=[r for r in trial.readings if not r.over_range]
        observed=[r.mean for r in readings]
        for label,overrides in variants.items():
            started=time.perf_counter();params=base|overrides
            jet,initial=nearfield.hydrogen_jet(**params)
            profile={}
            def record(frame,event,arg):
                if event=='call':
                    f=frame.f_code.co_filename
                    if f.startswith(str(ROOT/'src')):
                        profile[f]=profile.get(f,0)+1
            if label=='baseline':sys.setprofile(record)
            solution=jet.run(initial,distmx=nearfield.STEP,smax=250.)
            sys.setprofile(None)
            trajectory=nearfield.Trajectory(jet.th.table,solution.rows)
            predictions=[]
            for r in readings:
                x,y=_source_coordinates(r,trial.wind_direction)
                predictions.append(trajectory.concentration_at(x,y,r.height))
            item=dict(test=trial.test,variant=label,inputs=params,
                runtime_s=time.perf_counter()-started,metrics_vs_means=metrics(observed,predictions),
                source=asdict(jet.axisymmetric_source),coefficients=asdict(jet.k),
                states={str(x):asdict(trajectory.at(x)) if trajectory.at(x) else None for x in (5.,10.,30.,50.,100.)},
                sensors=[dict(sensor=r.sensor,observed_mean_vol_pct=r.mean,predicted_vol_pct=float(p)) for r,p in zip(readings,predictions)],
                executed_solver_files=profile if label=='baseline' else {})
            result.append(item)
            print(json.dumps(dict(test=trial.test,variant=label,MAE=item['metrics_vs_means']['MAE_vol_pct_points'],
                MAPE_0p5=item['metrics_vs_means']['MAPE_at_least_0p5_percent']),ensure_ascii=False),flush=True)
            if label!='baseline':continue
            for operator in ('reported_direction_distribution','release_axis_90_diagnostic'):
                if operator=='reported_direction_distribution':
                    nodes,weights=hermgauss(31);weights=weights/math.sqrt(math.pi)
                    offsets=nodes*math.sqrt(2)*(10.67 if trial.test==4 else 15.)
                    axes=trial.wind_direction+offsets
                else:
                    axes=np.array([270.]);weights=np.array([1.])
                pred=[sum(w*trajectory.concentration_at(*_source_coordinates(r,float(axis)),r.height)
                          for axis,w in zip(axes,weights)) for r in readings]
                result.append(dict(test=trial.test,variant=operator,
                    status='observation_operator_or_axis_diagnostic_only_not_a_yaw_momentum_solution',
                    metrics_vs_means=metrics(observed,pred),
                    sensors=[dict(sensor=r.sensor,observed_mean_vol_pct=r.mean,predicted_vol_pct=float(p)) for r,p in zip(readings,pred)]))
    return dict(status='diagnostic_not_promoted_no_parameter_fit',records=result,
        hashes={str(p):digest(p) for p in (Path(__file__),ROOT/'src/degali/validation/nearfield.py',ROOT/'src/degali/core/jetplume.py')})


if __name__=='__main__':
    out=ROOT/'outputs/degali-slabx-module-sensitivity-2026-10-19'
    out.mkdir(exist_ok=False)
    data=run()
    (out/'sensitivity.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
