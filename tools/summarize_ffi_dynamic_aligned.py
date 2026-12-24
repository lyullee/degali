"""Summarise completed, aligned FFI A/O1 replays without averaging away C(t)."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from degali.validation.open_channel_h2 import read_open_channel_h2_csv


def window_score(records,start,end):
    rows=[r for r in records if start<=float(r["time_s"])<=end]
    o=np.array([float(r["observed_vol_pct"]) for r in rows])
    p=np.array([float(r["predicted_vol_pct"]) for r in rows])
    e=p-o
    floor=o>=.5;positive=o>0
    payload=dict(start_s=start,end_s=end,n_samples=len(rows),
        MAE_vol_pct_points=float(np.mean(abs(e))),RMSE_vol_pct_points=float(np.sqrt(np.mean(e*e))),
        bias_vol_pct_points=float(np.mean(e)),
        MAPE_observed_positive_pct=float(100*np.mean(abs(e[positive])/o[positive])),
        MAPE_observed_at_least_0p5_vol_pct=float(100*np.mean(abs(e[floor])/o[floor])))
    for threshold in (2.,4.):
        obs=o>=threshold;pred=p>=threshold
        tp=int(np.sum(obs & pred));fn=int(np.sum(obs & ~pred));fp=int(np.sum(~obs & pred))
        payload[f"threshold_{threshold:g}_vol_pct"]=dict(tp=tp,fn=fn,fp=fp,
            sample_recall=None if tp+fn==0 else tp/(tp+fn),
            sample_precision=None if tp+fp==0 else tp/(tp+fp))
    return payload


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--control-directory",type=Path,required=True)
    p.add_argument("--obstacle-directory",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    data={};metrics=[]
    for case,directory in (("A",args.control_directory),("O1",args.obstacle_directory)):
        path=directory/f"{case}-dynamic-results.json"
        result=json.loads(path.read_text())
        if result["completed_event_time_s"]!=120:
            raise ValueError(f"{case} incomplete")
        with (directory/f"{case}-aligned-traces.csv").open(newline="") as f:
            records=list(csv.DictReader(f))
        windows=[window_score(records,0,120),window_score(records,60,120)]
        thresholds={}
        for threshold in ("2.0","4.0"):
            positive=[s for s in result["sensors"] if s["thresholds"][threshold]["observed_arrival_s"] is not None]
            hit=[s for s in positive if s["thresholds"][threshold]["predicted_arrival_s"] is not None]
            errors=[s["thresholds"][threshold]["arrival_error_s"] for s in hit]
            thresholds[threshold]=dict(observed_positive_sensor_count=len(positive),
                predicted_detected_count=len(hit),missed_sensor_count=len(positive)-len(hit),
                median_arrival_error_s_among_hits=None if not errors else float(np.median(errors)))
        record=dict(case=case,n_sensors=result["n_sensors"],runtime_s=result["runtime_s"],
            windows=windows,thresholds=thresholds,
            maximum_mass_residual_kg=max(c["maximum_mass_residual_kg"] for c in result["solver_chunks"]),
            original_result_path=str(path.resolve()),
            original_result_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        metrics.append(record)
        run=read_open_channel_h2_csv(result["contract"]["source_file"])
        data[case]=(run,records,result)
    args.output.mkdir(parents=True,exist_ok=False)
    summary=dict(status="conditional_measured_source_dynamic_diagnostic",cases=metrics,
        concentration_unit="vol% H2; absolute errors in volume percentage points",
        comparison_basis="native concentration samples on recorded clock, zero lag, initial state carried from t=0",
        remaining_limits=["independent logger synchronization unverified", "regularized source and open-end closure",
                          "surrogate O1 beam geometry", "0.1 m grid not nozzle-resolved", "sensor transfer function not calibrated"],
        comparison_to_previous_outdoor_FFI_MAPE_allowed=False)
    (args.output/"dynamic-comparison-summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(4,2,figsize=(12,11),constrained_layout=True)
    for col,case in enumerate(("A","O1")):
        run,records,result=data[case]
        keep=run.flow_time_s<=120
        axes[0,col].plot(run.flow_time_s[keep],run.mass_flow_g_s[keep],color="#0072b2",lw=1)
        axes[0,col].set(title=f"{case}: {'no obstacle' if case=='A' else 'conditional beam geometry'}",
                        ylabel="Measured q(t) (g/s)",xlim=(0,120))
        for row,label in enumerate(("sensor 3","sensor 6","sensor 14"),1):
            selected=[r for r in records if r["sensor"]==label]
            if not selected:
                axes[row,col].set_visible(False);continue
            t=[float(r["time_s"]) for r in selected]
            axes[row,col].plot(t,[float(r["observed_vol_pct"]) for r in selected],color="black",lw=1,label="Measured")
            axes[row,col].plot(t,[float(r["predicted_vol_pct"]) for r in selected],color="#d55e00",lw=1.6,label="DEGALI dynamic")
            axes[row,col].axhline(4,color="red",ls=":",lw=.7)
            axes[row,col].set(title=label,ylabel="H2 concentration (vol%)",xlim=(0,120))
        axes[3,col].set_xlabel("Recorded event time (s)")
        for ax in axes[:,col]:ax.grid(alpha=.2)
    axes[1,0].legend(loc="upper right",fontsize=8)
    fig.suptitle("Measured-source transient replay, 0–120 s; no fitted clock shift or concentration gain")
    fig.savefig(args.output/"dynamic-comparison.png",dpi=180)
    fig.savefig(args.output/"dynamic-comparison.pdf")
    plt.close(fig)
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
