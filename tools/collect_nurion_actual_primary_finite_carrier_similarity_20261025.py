"""Read-only recovery, invariant audit, and internal diameter-similarity audit."""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "outputs" / "nurion-actual-primary-finite-carrier-similarity-20261025"
REMOTE = "/scratch/r1021a02/ress_actual_primary_finite_carrier_similarity_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def main() -> None:
    tag = sys.argv[1]
    if not tag.isalnum(): raise ValueError("tag must be alphanumeric")
    output = BASE / f"snapshot_{tag}"; output.mkdir()
    code = f'''from pathlib import Path
import sys,tarfile
p=Path({REMOTE!r})
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as a:
 for f in sorted(list(p.glob('case_*.json'))+list(p.glob('terminal_*.json'))+list(p.glob('pbs_*.out'))+list(p.glob('pbs_*.err'))+[p/'design.json',p/'manifest.json']):
  if f.exists(): a.add(f,arcname=f.name,recursive=False)
'''
    fetched = subprocess.run(SSH + [f"{PYTHON} -"], input=code.encode(), capture_output=True, timeout=240)
    if fetched.returncode: raise RuntimeError(fetched.stderr.decode(errors="replace"))
    raw = fetched.stdout; (output / "snapshot.tar.gz").write_bytes(raw)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as a: a.extractall(output, filter="data")
    design = json.loads((BASE / "design.json").read_text())
    if json.loads((BASE / "manifest.json").read_text()) != json.loads((output / "manifest.json").read_text()): raise AssertionError("remote manifest mismatch")
    expected = {row["index"]: row for row in design["cases"]}; rows = []
    for file in sorted(output.glob("case_*.json")):
        row = json.loads(file.read_text()); original = expected.get(row["index"])
        if original is None or any(row.get(key) != value for key, value in original.items()): raise AssertionError(f"design mismatch {file.name}")
        rows.append(row)
    if len(rows) != len(expected) or {row["index"] for row in rows} != set(expected): raise AssertionError(f"incomplete recovery {len(rows)}/{len(expected)}")
    completed = [row for row in rows if row["status"].startswith("COMPLETED")]
    invariant_failures = [row["index"] for row in completed if not row.get("invariants_pass")]
    groups = defaultdict(list)
    keys = ("source_family", "source_pipe_diameter_mm", "source_bin", "air_to_initial_liquid_mass_ratio", "tail_liquid_fraction", "precision_label")
    for row in rows: groups[tuple(row[key] for key in keys)].append(row)
    similarity_failures = []
    for key, group in groups.items():
        if len(group) != 3: similarity_failures.append({"group": key, "reason": "missing diameter"}); continue
        statuses = {row["status"] for row in group}
        if len(statuses) != 1: similarity_failures.append({"group": key, "reason": "diameter-dependent status", "statuses": sorted(statuses)}); continue
        if not next(iter(statuses)).startswith("COMPLETED"): continue
        finals = [row["final"] for row in group]
        def spread(name): return max(item[name] for item in finals) - min(item[name] for item in finals)
        checks = {"released_fraction": spread("released_fraction"), "gas_temperature_K": spread("gas_temperature_K")}
        if all(item["liquid_temperature_K"] is not None for item in finals): checks["liquid_temperature_K"] = spread("liquid_temperature_K")
        if (checks["released_fraction"] > 5e-8 or checks["gas_temperature_K"] > 5e-6
                or checks.get("liquid_temperature_K", 0.0) > 5e-6):
            similarity_failures.append({"group": key, "reason": "state spread", **checks})
        if all(row.get("tail") for row in group):
            scaled = [row["tail"]["liquid_extinction_time_s"] / row["diameter_m"] ** 2 for row in group]
            if max(scaled) - min(scaled) > 1e-3:
                similarity_failures.append({"group": key, "reason": "scaled extinction-time spread", "spread_s_m2": max(scaled)-min(scaled)})
    audit = {"status": "RECOVERED_AND_MANIFEST_AUDITED_NOT_PHYSICALLY_VALIDATED", "expected_conditions": len(expected), "recovered_conditions": len(rows), "status_counts": dict(Counter(row["status"] for row in rows)), "completed_conditions": len(completed), "completed_invariant_failures": invariant_failures, "diameter_similarity_groups": len(groups), "diameter_similarity_failures": similarity_failures, "completed_max_abs_enthalpy_residual_J": max((abs(row["total_enthalpy_residual_J"]) for row in completed), default=None), "remote_manifest_matches_submission": True, "nonempty_stderr_files": [file.name for file in output.glob("pbs_*.err") if file.stat().st_size], "archive_sha256": hashlib.sha256(raw).hexdigest(), "scope": design["scope"], "physical_validation": False, "recipient_qualified": False}
    (output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n"); print(json.dumps(audit, indent=2))
if __name__ == "__main__": main()
