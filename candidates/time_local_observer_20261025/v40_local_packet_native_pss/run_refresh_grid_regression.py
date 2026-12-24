"""Refresh-grid convergence and mass-allocation audit for v40."""
from __future__ import annotations

import json
import hashlib
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(REPO / "tools"))
from local_packet_transport import LocalPacketNativePSS
from run_causal_native_source_experiment import load_case

def plain(x):
    if isinstance(x, np.ndarray): return x.tolist()
    if isinstance(x, dict): return {str(k):plain(v) for k,v in x.items()}
    if isinstance(x, (list,tuple)): return [plain(v) for v in x]
    if isinstance(x, (np.floating,np.integer)): return x.item()
    return x

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def trace_metrics(series, *, threshold_kg_m3):
    complete=all(row["status"]=="COMPLETED_LOCAL_NATIVE_PSS_PACKET" for row in series)
    if not complete:
        return {"status":"WITHHELD_INCOMPLETE_PACKET_COVERAGE","cmax_kg_m3":None,
                "toxic_integral_kg_s_m3":None,"first_threshold_crossing_s":None}
    t=np.asarray([row["time_s"] for row in series]); c=np.asarray([row["cc_kg_m3"] for row in series])
    crossed=np.flatnonzero(c>=threshold_kg_m3)
    return {"status":"COMPLETED","window_s":[float(t[0]),float(t[-1])],"cmax_kg_m3":float(c.max()),
            "toxic_integral_kg_s_m3":float(np.trapezoid(c,t)),
            "first_threshold_crossing_s":None if not len(crossed) or crossed[0]==0 else float(t[crossed[0]]),
            "threshold_status":"WITHHELD_WINDOW_START_ALREADY_ABOVE_THRESHOLD" if len(crossed) and crossed[0]==0 else ("NO_CROSSING_IN_COMPLETE_WINDOW" if not len(crossed) else "COMPLETED")}

def run_grid(case, er1, grid, times, *, source_step_s, pss_dx_m):
    start=time.perf_counter(); model=LocalPacketNativePSS(case,er1=er1,source_step_s=source_step_s,pss_distance_step_m=pss_dx_m)
    for h in grid[1:]: model.advance_to(float(h))
    series=[model.sensor(distance_m=30.,time_s=t) for t in times]
    probe=model.packets[100]
    return {"runtime_s":time.perf_counter()-start,"grid_s":grid,"source_step_s":source_step_s,"pss_distance_step_m":pss_dx_m,
            "sensors":series,"metrics":trace_metrics(series,threshold_kg_m3=.02),
            "coverage":model.support_coverage(distance_m=30.,start_s=float(times[0]),end_s=float(times[-1])),
            "mass_geometry_probe":model.packet_mass_consistency(probe,distance_m=30.),
            "closure":model.closure(),"packet_failures":model.packet_failures}

def compare(reference, other):
    rows=[]
    for a,b in zip(reference["sensors"],other["sensors"]):
        row={"time_s":a["time_s"],"reference_status":a["status"],"other_status":b["status"]}
        if a["status"]==b["status"]=="COMPLETED_LOCAL_NATIVE_PSS_PACKET":
            row["cc_reference_kg_m3"]=a["cc_kg_m3"];row["cc_other_kg_m3"]=b["cc_kg_m3"]
            row["absolute_difference"]=abs(a["cc_kg_m3"]-b["cc_kg_m3"])
        rows.append(row)
    return rows

def main():
    case,er1,inputs=load_case(variable=False)
    grids={"30s":[0.,30.,60.],"15s":[0.,15.,30.,45.,60.],"10s":[0.,10.,20.,30.,40.,50.,60.]}
    # Same fixed time grid for every source/distance refinement.  The window
    # crosses finite interval packet supports; withheld points remain missing.
    sample=[19.5+0.05*i for i in range(21)]
    base_grid=grids["10s"]
    source_refinement={f"source_{step:g}":run_grid(case,er1,base_grid,sample,source_step_s=step,pss_dx_m=.25) for step in (.2,.1,.05)}
    pss_refinement={f"pss_{dx:g}":run_grid(case,er1,base_grid,sample,source_step_s=.1,pss_dx_m=dx) for dx in (.5,.25,.125)}
    refresh_runs={name:run_grid(case,er1,grid,sample,source_step_s=.1,pss_dx_m=.25) for name,grid in grids.items()}
    report={"candidate":"v40_local_packet_native_pss","original_source_unchanged":True,
            "test":"same source, three refresh grids, local packet kinematics/no ALEPH-RMAX, source-to-packet allocation closure",
            "input_hashes":inputs,"code_hashes":{
                "local_packet_transport.py":sha(HERE/"local_packet_transport.py"),
                "causal_native_source.py":sha(Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\results\ress_revision_20261023\causal_native_source_candidate\causal_native_source.py")),
                "native_downwind.py":sha(Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\results\ress_revision_20261023\causal_native_source_candidate\degadisx_pkg\degadisx\core\downwind.py")),
            },"fixed_time_grid_s":sample,"source_refinement":source_refinement,"pss_refinement":pss_refinement,"refresh_runs":refresh_runs,
            "refresh_comparison_to_10s":{"30s":compare(refresh_runs["10s"],refresh_runs["30s"]),"15s":compare(refresh_runs["10s"],refresh_runs["15s"] )},
            "source_comparison_to_0p05":{"0p2":compare(source_refinement["source_0.05"],source_refinement["source_0.2"]),"0p1":compare(source_refinement["source_0.05"],source_refinement["source_0.1"])},
            "pss_comparison_to_0p125":{"0p5":compare(pss_refinement["pss_0.125"],pss_refinement["pss_0.5"]),"0p25":compare(pss_refinement["pss_0.125"],pss_refinement["pss_0.25"])},
            "published_native_fixture_comparison":{"status":"WITHHELD_INCOMPATIBLE_PHYSICS_CONTRACT","detail":"Native published Burro/REDIPHEM verification is LNG field data and native steady/transient observer parity; v40 is NH3 finite local packets with a new rectangular support/RK2 hypothesis. No cross-claim is made."}}
    allruns=list(source_refinement.values())+list(pss_refinement.values())+list(refresh_runs.values())
    closure_ok=all(abs(run["closure"]["allocation_residual_kg"])<1e-8 and run["closure"]["future_source_queries"]==0 for run in allruns)
    complete=all(run["metrics"]["status"]=="COMPLETED" for run in allruns)
    report["window_numerics_status"]="PASS" if closure_ok and complete else "FAIL_OR_WITHHELD"
    report["full_event_risk_status"]="WITHHELD_WINDOW_START_ALREADY_ABOVE_THRESHOLD; no zero-imputed first crossing or full-event toxic integral"
    report["status"]="CONDITIONAL_WINDOW_ONLY" if closure_ok and complete else "WITHHELD_INCOMPLETE_RISK_INTEGRALS"
    (HERE/"refresh_grid_audit.json").write_text(json.dumps(plain(report),indent=2),encoding="utf-8")
    print(json.dumps(plain(report),indent=2))
    if report["status"]!="PASS":raise SystemExit(1)
if __name__=="__main__":main()
