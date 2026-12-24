"""Cold-start, measured-source DEGALI replay on the published FFI clocks.

Uses the existing composition-buoyant finite-volume solver, without fitted
clock shifts or sensor gains. The shared recorded zero is an explicit
conditional assumption; the two loggers have no verified synchronization.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict, replace
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from degali.addons.fast_obstacle_transport_3d import FastObstacleReceptor3D
from degali.addons.resolved_obstacle_flow_3d import (
    ResolvedSourceMomentumHistory3D, solve_resolved_obstacle_flow_3d,
)
from degali.addons.semi_fv_obstacle import SourceRateSchedule
from degali.addons.site_geometry import AxisAlignedCuboid
from degali.validation.open_channel_h2_obstacle import (
    conditional_ffi_o1_crossbeam_assembly, load_open_channel_h2_obstacle_benchmark,
)
from run_ffi_control_transient_smoke import build_config


def json_finite(value):
    """Undefined zero-wind pressure diagnostics are null, never a fake zero."""
    if isinstance(value, dict):
        return {key:json_finite(item) for key,item in value.items()}
    if isinstance(value, (list,tuple)):
        return [json_finite(item) for item in value]
    if isinstance(value, (float,np.floating)) and not math.isfinite(float(value)):
        return None
    return value


def json_write(path, payload):
    path.write_text(json.dumps(json_finite(payload), indent=2, allow_nan=False), encoding="utf-8")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measured_schedule(run, duration, guard=0.02):
    """Retain exact recorded-clock interpolation over the scored interval.

    Solver requires a zero endpoint. Put it strictly AFTER the scored stop;
    no artificial shutoff or tail extrapolation enters scored concentrations.
    """
    if duration > min(run.flow_time_s[-1], run.sensor_time_s[-1]):
        raise ValueError("scored horizon exceeds measured source/sensor overlap")
    if run.flow_time_s[0] != 0 or run.sensor_time_s[0] != 0:
        raise ValueError("expected separately recorded zero origins")
    t = np.r_[0.0, run.flow_time_s[(run.flow_time_s > 0) & (run.flow_time_s < duration)], duration]
    raw_q = np.interp(t, run.flow_time_s, run.mass_flow_g_s) * 1e-3
    q = np.maximum(raw_q, 0.0)
    return SourceRateSchedule(tuple(np.r_[t, duration+guard]), tuple(np.r_[q, 0.0]),
                              source_id=f"{run.source_path.name}:recorded-flow-zero-origin",
                              rate_operator="linear"), {
        "negative_flow_nodes_clamped_to_zero": int(np.sum(raw_q < 0)),
        "negative_flow_area_removed_kg": float(np.trapezoid(q-raw_q, t)),
        "physical_clamp_rule": "negative mass inflow is zero; no baseline subtraction or timing fit",
        "source_mass_in_scored_interval_kg": float(np.trapezoid(q, t)),
        "synthetic_schedule_zero_s": duration+guard,
        "synthetic_shutoff_inside_scored_interval": False,
    }


def aligned_observations(run, label, model_t, model_c, duration):
    """Compare at native sensor times, never extrapolate either trace."""
    values = run.sensor_percent[label]
    keep = (np.isfinite(values) & (run.sensor_time_s >= model_t[0])
            & (run.sensor_time_s <= min(duration, model_t[-1])))
    t = run.sensor_time_s[keep]
    return t, values[keep], np.interp(t, model_t, model_c)


def crossing(t, c, threshold):
    indices = np.flatnonzero(c >= threshold)
    return float(t[indices[0]]) if indices.size else None


def score(t, observed, predicted):
    error = predicted-observed
    positive = observed > 0
    significant = observed >= 0.5
    window = t >= 60.0
    threshold_rows = {}
    for threshold in (2.0, 4.0):
        oa, pa = observed >= threshold, predicted >= threshold
        ot, pt = crossing(t, observed, threshold), crossing(t, predicted, threshold)
        threshold_rows[str(threshold)] = dict(
            observed_arrival_s=ot, predicted_arrival_s=pt,
            arrival_error_s=None if ot is None or pt is None else pt-ot,
            observed_exceedance_duration_s=float(np.trapezoid(oa.astype(float), t)),
            predicted_exceedance_duration_s=float(np.trapezoid(pa.astype(float), t)),
            true_positive_samples=int(np.sum(oa & pa)), false_negative_samples=int(np.sum(oa & ~pa)),
            false_positive_samples=int(np.sum(~oa & pa)))
    return dict(n=len(t), MAE_vol_pct_points=float(np.mean(abs(error))),
        RMSE_vol_pct_points=float(np.sqrt(np.mean(error**2))), bias_vol_pct_points=float(np.mean(error)),
        MAPE_observed_positive_pct=(float(100*np.mean(abs(error[positive])/observed[positive])) if positive.any() else None),
        MAPE_observed_at_least_0p5_vol_pct=(float(100*np.mean(abs(error[significant])/observed[significant])) if significant.any() else None),
        n_observed_at_least_0p5_vol_pct=int(significant.sum()),
        MAE_60s_onward_vol_pct_points=(float(np.mean(abs(error[window]))) if window.any() else None),
        observed_peak_vol_pct=float(np.max(observed)), predicted_peak_vol_pct=float(np.max(predicted)),
        observed_peak_time_s=float(t[np.argmax(observed)]), predicted_peak_time_s=float(t[np.argmax(predicted)]),
        thresholds=threshold_rows)


def report(out, case_name, run, times, traces, runtime, contract, diagnostics):
    records, summary = [], []
    all_o, all_p, all_t = [], [], []
    for label, model_c in traces.items():
        t, o, p = aligned_observations(run, label, times, model_c, float(times[-1]))
        if not t.size:
            continue
        item = dict(sensor=label, **score(t, o, p))
        summary.append(item)
        all_t.extend(t); all_o.extend(o); all_p.extend(p)
        records.extend(dict(sensor=label, time_s=float(a), observed_vol_pct=float(b),
                            predicted_vol_pct=float(c), error_vol_pct_points=float(c-b)) for a,b,c in zip(t,o,p))
    if not records:
        return
    # Pooled concentration statistics only. Timing/duration requires individual sensors.
    pooled = score(np.asarray(all_t), np.asarray(all_o), np.asarray(all_p))
    pooled.pop("thresholds")
    pooled.pop("observed_peak_time_s"); pooled.pop("predicted_peak_time_s")
    payload = dict(case=case_name, status="conditional_dynamic_diagnostic_not_independent_validation",
        completed_event_time_s=float(times[-1]), runtime_s=runtime, n_sensors=len(summary),
        contract=contract, pooled=pooled, sensors=summary, solver_chunks=diagnostics,
        temporal_operator="native sensor timestamps vs interpolated dynamic prediction; no phase shift",
        sensor_response="not deconvolved; no event response-time calibration supplied",
        no_sensor_gain_fit=True, no_clock_shift_fit=True, promotion_allowed=False)
    json_write(out / f"{case_name}-dynamic-results.json", payload)
    with (out / f"{case_name}-aligned-traces.csv").open("w", newline="", encoding="utf-8") as f:
        writer=csv.DictWriter(f, fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
    np.savez_compressed(out / f"{case_name}-model-traces.npz", time_s=times, **traces)
    plot(out, case_name, run, times, traces, summary)
    print(json.dumps(dict(case=case_name, event_s=float(times[-1]), runtime_s=runtime,
                          MAE=pooled["MAE_vol_pct_points"], RMSE=pooled["RMSE_vol_pct_points"],
                          MAPE_0p5=pooled["MAPE_observed_at_least_0p5_vol_pct"])), flush=True)


def plot(out, case, run, t, traces, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Fixed spatial sample, not a selection by fit quality.
    selected=[f"sensor {i}" for i in (2,3,6,8,9,13,14,17,25) if f"sensor {i}" in traces]
    fig, axes=plt.subplots(3,3, figsize=(14,9), sharex=True, constrained_layout=True)
    for ax,label in zip(axes.flat,selected):
        native,observed,predicted=aligned_observations(run,label,t,traces[label],float(t[-1]))
        ax.plot(native,observed,color="black",lw=1,label="Measured")
        ax.plot(native,predicted,color="#d55e00",lw=1.4,label="DEGALI transient")
        ax.axhline(4,color="red",ls=":",lw=.7)
        ax.set(title=label, ylabel="H2 (vol%)",xlabel="Recorded event time (s)")
        ax.grid(alpha=.2)
    for ax in axes.flat[len(selected):]: ax.set_visible(False)
    axes.flat[0].legend(fontsize=8)
    fig.suptitle(f"FFI {case}: cold start and measured q(t); shared-zero assumption, no time fitting")
    fig.savefig(out/f"{case}-dynamic-sensors.png",dpi=170);plt.close(fig)


def run_case(case, benchmark, args, out):
    run=case.runs[args.repeat]
    duration=float(args.duration_s)
    schedule,source_audit=measured_schedule(run,duration)
    base=build_config(duration_s=schedule.duration_s,cell_size_m=args.cell_size_m)
    obstacles=()
    if case.obstacle:
        obstacles=tuple(AxisAlignedCuboid(b.y_min_m,b.y_max_m,b.x_min_m,b.x_max_m,
                         b.z_min_m,b.z_max_m,b.label)
                        for b in conditional_ffi_o1_crossbeam_assembly(edge_margin_m=.21))
    receptors=[];omitted=[]
    for sensor in benchmark.sensor_receptors:
        pos=(sensor.position_m[1],sensor.position_m[0],sensor.position_m[2])
        # Conservative exclusion of interpolation stencils intersecting surrogate solids.
        if any(b.x_min_m-args.cell_size_m<=pos[0]<=b.x_max_m+args.cell_size_m
               and b.y_min_m-args.cell_size_m<=pos[1]<=b.y_max_m+args.cell_size_m
               and b.z_min_m-args.cell_size_m<=pos[2]<=b.z_max_m+args.cell_size_m for b in obstacles):
            omitted.append(sensor.sensor_id)
        else: receptors.append(FastObstacleReceptor3D(sensor.sensor_id,pos))
    rho=101325*.00201588/(8.314462618*293.0)
    area=math.pi*(.0046/2)**2
    # Existing source handoff shape retained, measured mass and nozzle momentum now share q(t).
    velocity=tuple(float(-q/(rho*area)) for q in schedule.rate_kg_s)
    momentum=ResolvedSourceMomentumHistory3D(time_s=schedule.time_s,
        u_m_s=tuple(0.0 for _ in velocity),v_m_s=tuple(0.0 for _ in velocity),w_m_s=velocity,
        history_id="recorded-mass-flow-ideal-H2-nozzle-momentum-no-fit")
    config=replace(base,source_schedule=schedule,source_momentum_velocity_history=momentum,
        source_momentum_velocity_m_s=(0.,0.,0.),obstacles=obstacles,
        scalar_time_step_s=args.step_s,store_scalar_fields=False)
    contract=dict(source_file=str(run.source_path),source_sha256=sha(run.source_path),
        source_clock_offset_s=0.0,sensor_clock_offset_s=0.0,
        clock_status="conditional: recorded zeros shared, no measured logger offset",
        physical_initialization="quiescent hydrogen-free air at recorded t=0",
        source=source_audit,source_position_m=config.source_position_m,
        source_sigma_xyz_m=config.source_sigma_xyz_m,
        source_handoff_status="existing regularized low-Mach control-source handoff; not measured",
        source_momentum_status="q(t)/(ideal H2 density * physical nozzle area), ambient T/P assumed",
        obstacle_status="conditional two-beam geometry" if case.obstacle else "unobstructed channel",
        cell_size_m=args.cell_size_m,step_s=args.step_s,omitted_solid_stencil_sensors=omitted,
        experimental_sensor_interval_median_s=float(np.median(np.diff(run.sensor_time_s))),
        source_record_end_s=float(run.flow_time_s[-1]),sensor_record_end_s=float(run.sensor_time_s[-1]),
        fitted_parameters=False,script_sha256=sha(Path(__file__)))
    json_write(out/f"{case.article_case}-input-contract.json",contract)
    print(f"START {case.article_case} from recorded 0 to {duration:g}s",flush=True)
    restart=None; times=np.array([],dtype=float);traces={r.label:np.array([]) for r in receptors}
    diagnostics=[];runtime=0.0
    for stop in np.r_[np.arange(args.chunk_s,duration,args.chunk_s),duration]:
        began=time.perf_counter()
        try:
            result=solve_resolved_obstacle_flow_3d(config,receptors=receptors,restart_state=restart,stop_time_s=float(stop))
        except Exception as exc:
            json_write(out/f"{case.article_case}-failure.json",dict(error=repr(exc),
                last_completed_time_s=0.0 if restart is None else restart.time_s,contract=contract))
            raise
        runtime+=time.perf_counter()-began
        start=0 if restart is None else 1
        times=np.r_[times,result.time_s[start:]]
        for label in traces: traces[label]=np.r_[traces[label],result.receptor_traces_vol_percent[label][start:]]
        diagnostics.append(dict(stop_s=float(stop),cumulative_runtime_s=runtime,
            maximum_mass_residual_kg=float(np.max(abs(result.mass_residual_kg))),
            maximum_continuity_residual=float(np.max(abs(result.continuity_residual_kg_m3_s))),
            solver=result.diagnostics))
        restart=result.restart_state
        report(out,case.article_case,run,times,traces,runtime,contract,diagnostics)
    return runtime


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--cases",nargs="+",default=["A","O1"])
    p.add_argument("--repeat",type=int,default=0)
    p.add_argument("--duration-s",type=float,default=120)
    p.add_argument("--chunk-s",type=float,default=10)
    p.add_argument("--step-s",type=float,default=.02)
    p.add_argument("--cell-size-m",type=float,default=.1)
    args=p.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    shutil.copy2(Path(__file__),out/"replay-script-snapshot.py")
    b=load_open_channel_h2_obstacle_benchmark(ROOT/"reference/hydrogen/open_channel_usn/obstacle_benchmark_registry_v1.json",
                                            ROOT/"reference/hydrogen/open_channel_usn")
    for name in args.cases:
        case=next(c for c in b.cases if c.article_case==name)
        run_case(case,b,args,out)


if __name__=="__main__":main()
