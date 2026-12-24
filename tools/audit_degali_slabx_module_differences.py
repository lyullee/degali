"""Read-only model audit; stored-field rescoring is not a matched solver contest."""
from __future__ import annotations

import ast
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SLAB = ROOT.parent.parent / "SLABx_LH2"
CAPSULE = SLAB / "PSEP_plot_code_20261007"
sys.path.insert(0, str(ROOT / "src"))
from degali.validation.spadeadam import load


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def metrics(o, p):
    o, p = np.asarray(o, float), np.asarray(p, float)
    e = p-o
    result = dict(n=len(o), MAE_vol_pct_points=float(np.mean(abs(e))),
                  RMSE_vol_pct_points=float(np.sqrt(np.mean(e*e))),
                  bias_vol_pct_points=float(np.mean(e)))
    for label, keep in (("positive", o>0), ("at_least_0p5", o>=.5), ("at_least_1", o>=1)):
        result[f"n_{label}"] = int(keep.sum())
        result[f"MAPE_{label}_percent"] = float(100*np.mean(abs(e[keep])/o[keep])) if keep.any() else None
    for threshold in (2,4):
        a,b=o>=threshold,p>=threshold
        result[f"threshold_{threshold}"] = dict(observed_positive=int(a.sum()),
            predicted_positive=int(b.sum()),false_negative=int((a&~b).sum()),
            false_positive=int((~a&b).sum()),agreement=int((a==b).sum()))
    return result


def inventory(root):
    output=[]
    for path in sorted(root.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        raw=path.read_text(encoding="utf-8-sig")
        tree=ast.parse(raw)
        output.append(dict(path=str(path),sha256=digest(path),lines=len(raw.splitlines()),
            classes=[dict(name=n.name,line=n.lineno) for n in tree.body if isinstance(n,ast.ClassDef)],
            functions=[dict(name=n.name,line=n.lineno) for n in tree.body if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef))],
            imports=[ast.unparse(n) for n in ast.walk(tree) if isinstance(n,(ast.Import,ast.ImportFrom))]))
    return output


def audit():
    observed={(t.test,r.sensor):r for t in load() for r in t.readings}
    slab_rows=rows(CAPSULE/"model-comparison/outputs/ffi_v1215_current_goal_audit/current_full_sensor_status.csv")
    slab={(int(r["test"]),r["sensor"]):r for r in slab_rows}
    dpath=ROOT/"outputs/original-model-comparison-2026-10-19-v1/ffi-sensor-comparison.csv"
    deg={(int(r["test"]),r["sensor"]):r for r in rows(dpath) if r["model"]=="DEGALI"}
    paired=[]
    for key,r in sorted(deg.items()):
        obs=observed[key]; s=slab[key]
        if abs(float(s["observed"])-obs.mean)>1e-10:
            raise ValueError(f"Observation mismatch {key}")
        if abs(float(r["observed_vol_pct"])-obs.peak)>1e-10:
            raise ValueError(f"Peak mismatch {key}")
        paired.append(dict(test=key[0],sensor=key[1],radius_m=obs.radius,height_m=obs.height,
            bearing_deg=obs.bearing,observed_mean_vol_pct=obs.mean,observed_peak_vol_pct=obs.peak,
            degali_stored_vol_pct=float(r["predicted_vol_pct"]),slabx_stored_vol_pct=float(s["model"]),
            slabx_route=s["route"]))
    scores={}
    for test in (4,6,"pooled"):
        subset=[r for r in paired if test=="pooled" or r["test"]==test]
        scores[str(test)]={}
        for model in ("degali","slabx"):
            for observable in ("mean","peak"):
                scores[str(test)][f"{model}_vs_{observable}"]=metrics(
                    [r[f"observed_{observable}_vol_pct"] for r in subset],
                    [r[f"{model}_stored_vol_pct"] for r in subset])
    for t in (4,6):
        part=[r for r in paired if r["test"]==t]
        scores[str(t)]["by_height_mean"]= {str(z):{m:metrics(
            [r["observed_mean_vol_pct"] for r in part if r["height_m"]==z],
            [r[f"{m}_stored_vol_pct"] for r in part if r["height_m"]==z])
            for m in ("degali","slabx")} for z in sorted({r["height_m"] for r in part})}
    all_slab={str(t):metrics([float(r["observed"]) for r in slab_rows if t=="pooled" or int(r["test"])==t],
                           [float(r["model"]) for r in slab_rows if t=="pooled" or int(r["test"])==t])
              for t in (*range(1,8),"pooled")}
    inv=dict(degali=inventory(ROOT/"src/degali"),
        slabx_lh2=inventory(SLAB/"slabx-lh2/source/slabx-lh2/slabx_lh2"),
        slabx_core=inventory(SLAB/"_audit_slabx_106_20260824/slabx/src/slabx"),
        slabx_research_addons=inventory(SLAB/"model-comparison/addons"))
    files=[dpath,CAPSULE/"model-comparison/outputs/ffi_v1215_current_goal_audit/current_full_sensor_status.csv",
           ROOT/"src/degali/validation/nearfield.py",ROOT/"src/degali/core/jetplume.py",
           SLAB/"model-comparison/scripts/build_ffi_casewise_contour_overlays.py"]
    return dict(status="stored_field_rescoring_and_source_inventory_not_matched_input_validation",
        score_unit="H2 vol%; absolute errors in vol% points",
        observational_identity="same 60 FFI Test4/6 sensor IDs; exact mean and peak agreement verified",
        limitations=["Model inputs and operators remain different; this is not a solver superiority benchmark",
                     "SLABx research field is not its public operational core",
                     "No sensor gains, phase shifts or physical model changes applied"],
        paired_scores=scores,slabx_all_210=all_slab,paired_records=paired,
        inventory_counts={k:len(v) for k,v in inv.items()},inventory=inv,
        hashes={str(p):digest(p) for p in files})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"outputs/degali-slabx-module-audit-2026-10-19-v2")
    out=parser.parse_args().output.resolve()
    out.mkdir(exist_ok=False)
    result=audit()
    (out/"audit.json").write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    (out/"reproduce.py").write_text(Path(__file__).read_text(encoding="utf-8"),encoding="utf-8")
    print(json.dumps(dict(inventory_counts=result["inventory_counts"], paired_scores={t:{k:v for k,v in s.items() if k.endswith("mean") or k.endswith("peak")} for t,s in result["paired_scores"].items()}),ensure_ascii=False,indent=2))
