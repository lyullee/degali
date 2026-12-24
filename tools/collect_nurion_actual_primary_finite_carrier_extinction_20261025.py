"""Read-only recovery and acceptance audit for the long-horizon extinction control."""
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
BASE = ROOT / "outputs" / "nurion-actual-primary-finite-carrier-extinction-20261025"
REMOTE = "/scratch/r1021a02/ress_actual_primary_finite_carrier_extinction_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def main() -> None:
    tag = sys.argv[1]
    if not tag.isalnum(): raise ValueError("tag must be alphanumeric")
    output = BASE / f"snapshot_{tag}"; output.mkdir()
    command = f'''from pathlib import Path
import sys,tarfile
p=Path({REMOTE!r})
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as a:
 for f in sorted(list(p.glob('case_*.json'))+list(p.glob('terminal_*.json'))+list(p.glob('pbs_*.out'))+list(p.glob('pbs_*.err'))+[p/'design.json',p/'manifest.json']):
  if f.exists(): a.add(f,arcname=f.name,recursive=False)
'''
    fetched = subprocess.run(SSH + [f"{PYTHON} -"], input=command.encode(), capture_output=True, timeout=240)
    if fetched.returncode: raise RuntimeError(fetched.stderr.decode(errors="replace"))
    raw = fetched.stdout; (output / "snapshot.tar.gz").write_bytes(raw)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as archive: archive.extractall(output, filter="data")
    design = json.loads((BASE / "design.json").read_text())
    if json.loads((BASE / "manifest.json").read_text()) != json.loads((output / "manifest.json").read_text()): raise AssertionError("remote manifest mismatch")
    expected = {row["index"]: row for row in design["cases"]}; rows = []
    for file in sorted(output.glob("case_*.json")):
        row = json.loads(file.read_text()); original = expected.get(row["index"])
        if original is None or any(row.get(key) != value for key, value in original.items()): raise AssertionError(f"design mismatch {file.name}")
        rows.append(row)
    if len(rows) != len(expected) or {row["index"] for row in rows} != set(expected): raise AssertionError(f"incomplete recovery {len(rows)}/{len(expected)}")
    tail_rows = [row for row in rows if row["control_type"] == "all_gas_tail_recovery"]
    liquid_rows = [row for row in rows if row["control_type"] == "liquid_retaining_tail_guard"]
    invariant_failures = [row["index"] for row in tail_rows if not row.get("invariants_pass")]
    guard_failures = [row["index"] for row in liquid_rows if not row.get("invariants_pass")]
    groups = defaultdict(list)
    for row in tail_rows: groups[(row["source_family"], row["source_pipe_diameter_mm"], row["source_bin"], row["tail_liquid_fraction"])].append(row)
    similarity_failures = []
    for key, group in groups.items():
        if len(group) != 3: similarity_failures.append({"group": key, "reason": "missing diameter"}); continue
        scaled = [row["tail"]["liquid_extinction_time_s"] / row["diameter_m"] ** 2 for row in group]
        relative_spread = (max(scaled) - min(scaled)) / max(abs(max(scaled)), 1.0)
        # This internal scale is O(1e8 s m^-2); absolute 1e-3 is not a
        # meaningful tolerance and would turn roundoff into false failures.
        if relative_spread > 1e-7: similarity_failures.append({"group": key, "reason": "scaled extinction-time relative spread", "relative_spread": relative_spread, "spread_s_m2": max(scaled)-min(scaled)})
    refinements = defaultdict(list)
    for row in tail_rows: refinements[(row["source_family"], row["source_pipe_diameter_mm"], row["source_bin"], row["diameter_m"])].append(row)
    threshold_failures = []
    for key, group in refinements.items():
        if len(group) != 2: threshold_failures.append({"group": key, "reason": "missing threshold"}); continue
        values = [row["tail"]["liquid_extinction_time_s"] for row in group]
        if max(values) - min(values) > 1e-3 * max(values): threshold_failures.append({"group": key, "reason": "tail-threshold sensitivity", "spread_s": max(values)-min(values)})
    audit = {"status": "RECOVERED_AND_COMPONENT_AUDITED_NOT_PHYSICALLY_VALIDATED", "expected_conditions": len(expected), "recovered_conditions": len(rows), "status_counts": dict(Counter(row["status"] for row in rows)), "tail_completion_invariant_failures": invariant_failures, "liquid_retaining_guard_failures": guard_failures, "diameter_similarity_failures": similarity_failures, "tail_threshold_failures": threshold_failures, "completed_tail_max_abs_enthalpy_residual_J": max((abs(row.get("total_enthalpy_residual_J", 0.0)) for row in tail_rows), default=None), "remote_manifest_matches_submission": True, "nonempty_stderr_files": [file.name for file in output.glob("pbs_*.err") if file.stat().st_size], "archive_sha256": hashlib.sha256(raw).hexdigest(), "scope": design["scope"], "physical_validation": False, "recipient_qualified": False}
    (output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__": main()
