"""Read-only recovery/integrity audit for exact saturated-entry controls."""
from __future__ import annotations

from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "outputs" / "nurion-saturated-entry-finite-carrier-20261025"
REMOTE = "/scratch/r1021a02/ress_saturated_entry_finite_carrier_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def main() -> None:
    tag=sys.argv[1]
    if not tag.isalnum(): raise ValueError("tag must be alphanumeric")
    output=BASE/f"snapshot_{tag}";output.mkdir()
    code=f'''from pathlib import Path
import sys,tarfile
p=Path({REMOTE!r})
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as a:
 for f in sorted(list(p.glob('case_*.json'))+list(p.glob('terminal_*.json'))+list(p.glob('pbs_*.out'))+list(p.glob('pbs_*.err'))+[p/'design.json',p/'manifest.json']):
  if f.exists(): a.add(f,arcname=f.name,recursive=False)
'''
    fetched=subprocess.run(SSH+[f"{PYTHON} -"],input=code.encode(),capture_output=True,timeout=180)
    if fetched.returncode: raise RuntimeError(fetched.stderr.decode(errors="replace"))
    raw=fetched.stdout;(output/"snapshot.tar.gz").write_bytes(raw)
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:gz") as a:a.extractall(output,filter="data")
    design=json.loads((BASE/"design.json").read_text());expected={r["index"]:r for r in design["cases"]}
    if json.loads((BASE/"manifest.json").read_text())!=json.loads((output/"manifest.json").read_text()):raise AssertionError("remote manifest mismatch")
    rows=[]
    for file in sorted(output.glob("case_*.json")):
        row=json.loads(file.read_text()); exp=expected.get(row["index"])
        if exp is None or any(row.get(k)!=v for k,v in exp.items()):raise AssertionError(f"design mismatch {file.name}")
        rows.append(row)
    if len(rows)!=len(expected) or {r["index"] for r in rows}!=set(expected):raise AssertionError(f"incomplete recovery {len(rows)}/{len(expected)}")
    complete=[r for r in rows if r["status"].startswith("COMPLETED")]
    audit={"status":"RECOVERED_AND_MANIFEST_AUDITED_NOT_PHYSICALLY_VALIDATED","expected_conditions":len(expected),"recovered_conditions":len(rows),"status_counts":dict(Counter(r["status"] for r in rows)),"completed_conditions":len(complete),"completed_invariant_failures":[r["index"] for r in complete if not r.get("invariants_pass")],"completed_temperature_nudge_true":[r["index"] for r in complete if r.get("temperature_nudge_applied")],"completed_max_abs_enthalpy_residual_J":max((abs(r["total_enthalpy_residual_J"]) for r in complete),default=None),"remote_manifest_matches_submission":True,"nonempty_stderr_files":[f.name for f in output.glob("pbs_*.err") if f.stat().st_size],"archive_sha256":hashlib.sha256(raw).hexdigest(),"scope":design["scope"],"physical_validation":False,"recipient_qualified":False}
    (output/"audit.json").write_text(json.dumps(audit,indent=2)+"\n");print(json.dumps(audit,indent=2))
if __name__=="__main__":main()
