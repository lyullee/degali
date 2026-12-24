"""Local source/provenance verification and FFI integration-step diagnostic.

No production source edits, fitting, new SLABx source runs or obstacle claims.
Requires the separately regenerated audit.json and sensitivity.json.
"""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tools")]
from audit_degali_slabx_module_differences import metrics
from audit_lh2_paper_baseline import _source_coordinates
from degali.validation import nearfield, spadeadam


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    output = ROOT / "outputs/degali-slabx-module-audit-2026-10-23"
    target = output / "verification.json"
    if target.exists():
        raise FileExistsError(target)
    current = read(output / "audit.json")
    previous = read(ROOT / "outputs/degali-slabx-module-audit-2026-10-19-v2/audit.json")
    fresh = read(output / "sensitivity.json")
    old_sensitivity = read(ROOT / "outputs/degali-slabx-module-sensitivity-2026-10-19/sensitivity.json")
    before = {r["path"]: r["sha256"] for v in previous["inventory"].values() for r in v}
    after = {r["path"]: r["sha256"] for v in current["inventory"].values() for r in v}
    checks = {}
    for name, payload in (
        ("saved_slabx_postprocessor_ablation", read(ROOT / "outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-postprocessor-ablation.json")),
        ("previous_sensitivity", old_sensitivity),
    ):
        checks[name] = {p: Path(p).is_file() and sha(p) == digest for p, digest in payload["hashes"].items()}
    chain = read(ROOT / "outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-field-chain.json")
    checks["archived_chain_fields"] = {r["path"]: Path(r["path"]).is_file() and sha(r["path"]) == r["sha256"] for r in chain["records"]}

    fresh_scores = []
    for new, old in zip(fresh["records"], old_sensitivity["records"], strict=True):
        assert (new["test"], new["variant"]) == (old["test"], old["variant"])
        fresh_scores.append(dict(test=new["test"], variant=new["variant"],
            metrics_exactly_reproduced=new["metrics_vs_means"] == old["metrics_vs_means"]))
    concentration_steps = []
    lateral_diagnostics = []
    for trial in spadeadam.load():
        if trial.test not in (4, 6):
            continue
        reference = next(r for r in fresh["records"] if r["test"] == trial.test and r["variant"] == "baseline")
        readings = [r for r in trial.readings if not r.over_range]
        baseline = np.array([r["predicted_vol_pct"] for r in reference["sensors"]])
        for step in (0.4, 0.1):
            start = time.perf_counter()
            jet, initial = nearfield.hydrogen_jet(**reference["inputs"])
            trajectory = nearfield.Trajectory(jet.th.table, jet.run(initial, distmx=step, smax=250.0).rows)
            predictions = np.array([trajectory.concentration_at(*_source_coordinates(r, trial.wind_direction), r.height) for r in readings])
            concentration_steps.append(dict(test=trial.test, integration_step_m=step,
                elapsed_s=time.perf_counter()-start,
                metrics=metrics([r.mean for r in readings], predictions),
                max_change_from_step_0p2_vol_pct_points=float(np.max(abs(predictions-baseline))),
                mean_change_from_step_0p2_vol_pct_points=float(np.mean(abs(predictions-baseline)))))
            if trial.test == 6 and step == 0.1:
                for reading in readings:
                    if reading.sensor not in ("OC_06", "OC_07", "OC_08", "OC_09"):
                        continue
                    x, y = _source_coordinates(reading, trial.wind_direction)
                    state = trajectory.at(x)
                    lateral_diagnostics.append(dict(sensor=reading.sensor, downwind_m=x, crosswind_m=y,
                        state=asdict(state), lateral_gaussian_multiplier=float(np.exp(-.5*(y/state.sy)**2)),
                        observed_mean_vol_pct=reading.mean,
                        predicted_vol_pct=float(trajectory.concentration_at(x,y,reading.height))))
            print(json.dumps(concentration_steps[-1], ensure_ascii=False), flush=True)
    test6 = [r for r in current["paired_records"] if r["test"] == 6]
    error = lambda r: abs(r["degali_stored_vol_pct"]-r["observed_mean_vol_pct"])
    largest = sorted(test6, key=error, reverse=True)[:3]
    result = dict(scope="Stored-field rescore; fresh DEGALI sensitivity and ODE-step diagnostics; not a matched-source solver contest",
        inventory_total=sum(current["inventory_counts"].values()),
        added_source_files=sorted(after.keys()-before.keys()),
        changed_source_files=sorted(p for p in before.keys() & after.keys() if before[p] != after[p]),
        removed_source_files=sorted(before.keys()-after.keys()),
        previous_paired_scores_exactly_reproduced=current["paired_scores"] == previous["paired_scores"],
        fresh_sensitivity_score_checks=fresh_scores,
        archived_artifact_hash_checks=checks,
        test6_top3_sensors=[r["sensor"] for r in largest],
        test6_top3_fraction_of_sum_absolute_error=sum(map(error,largest))/sum(map(error,test6)),
        integration_step_diagnostics=concentration_steps,
        sensor_geometry_diagnostics=lateral_diagnostics,
        production_solver_modified=False,
        new_slabx_source_to_sensor_run=False,
        obstacle_validation=False)
    result["diagnostic_script_sha256"] = sha(__file__)
    target.write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    print("Saved", target)


if __name__ == "__main__":
    main()
