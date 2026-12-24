"""Run the auditable four-layer coupled carrier--species TI021 candidate.

This is a structural diagnostic, not a calibrated field prediction.  It
deliberately disables the single-layer elevated-marker and wake reservoirs,
which are mutually exclusive with the prognostic z stack.
"""
import argparse
import inspect
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tools.score_ti021_dense_layer_hybrid import run


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--baseline',type=Path,
                        default=ROOT/'outputs/ti021-elevated-sweep-2026-10-19/trans02.json')
    parser.add_argument('--output',type=Path,
                        default=ROOT/'outputs/ti021-multilayer-coupled-species-carrier-2026-10-26.json')
    args=parser.parse_args()
    baseline=json.loads(args.baseline.read_text(encoding='utf-8'))
    params={key:value for key,value in baseline.items()
            if key in inspect.signature(run).parameters}
    params.update(
        h=baseline['horizontal_cell_size_m'],dt=baseline['max_dt_s'],
        source_dt=baseline['source_time_step_s'],vertical_layers=4,
        vertical_observation_profile='multilayer',
        vertical_mixing_diffusivity_m2_s=.02,height_resolved_wall_flux=True,
        multilayer_species_flux_scheme='coupled_carrier_upwind',
        wall_impulse_elevated_transfer_fraction=0.0,
        wall_flux_elevated_transfer_fraction=0.0,
        initial_elevated_species_fraction=0.0,
        wall_impulse_wake_capture_rate_s_inv=0.0,
    )
    args.output.parent.mkdir(parents=True,exist_ok=True)
    started=time.perf_counter()
    result=run(args.output,**params)
    result['comparison_note']=(
        'Four-layer structural candidate with coupled carrier-species face '
        'flux and conservative aggregate-to-layer species remap; no receptor '
        'calibration or elevated-marker/wake reservoir.')
    result['baseline_source']=str(args.baseline.resolve())
    result['runtime_with_audit_s']=time.perf_counter()-started
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False),
                           encoding='utf-8')
    print(json.dumps({key:result[key] for key in (
        'dose_mape_percent','prediction_runtime_s','runtime_with_audit_s',
        'status')},indent=2))


if __name__=='__main__':
    main()
