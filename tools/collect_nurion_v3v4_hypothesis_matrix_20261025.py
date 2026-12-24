"""Read-only collector and integrity audit for the submitted v3/v4 matrix."""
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
BASE = ROOT / "outputs" / "nurion-v3v4-hypothesis-matrix-20261025"
REMOTE = "/scratch/r1021a02/ress_v3v4_hypothesis_matrix_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def main() -> None:
    tag = sys.argv[1]
    if not tag.isalnum():
        raise ValueError("tag must be alphanumeric")
    output = BASE / f"snapshot_{tag}"
    output.mkdir()
    remote_code = f'''from pathlib import Path
import io,sys,tarfile
p=Path({REMOTE!r})
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as t:
    for f in sorted(list(p.glob('v3_case_*.json'))+list(p.glob('v4_case_*.json'))+list(p.glob('terminal_*.json'))+list(p.glob('pbs_*.out'))+list(p.glob('pbs_*.err'))+[p/'manifest.json',p/'design.json']):
        if f.exists(): t.add(f,arcname=f.name,recursive=False)
'''
    fetched = subprocess.run(SSH + [f"{PYTHON} -"], input=remote_code.encode(), capture_output=True, timeout=120)
    if fetched.returncode:
        raise RuntimeError(fetched.stderr.decode(errors="replace"))
    archive_sha = hashlib.sha256(fetched.stdout).hexdigest()
    (output / "snapshot.tar.gz").write_bytes(fetched.stdout)
    with tarfile.open(fileobj=io.BytesIO(fetched.stdout), mode="r:gz") as archive:
        archive.extractall(output, filter="data")
    design = json.loads((BASE / "design.json").read_text())
    remote_manifest = json.loads((output / "manifest.json").read_text())
    local_manifest = json.loads((BASE / "manifest.json").read_text())
    if remote_manifest != local_manifest:
        raise AssertionError("remote immutable manifest differs from local submission snapshot")
    expected = {("v3", row["index"]): row for row in design["v3"]} | {("v4", row["index"]): row for row in design["v4"]}
    rows = []
    for family, pattern in (("v3", "v3_case_*.json"), ("v4", "v4_case_*.json")):
        for file in sorted(output.glob(pattern)):
            row = json.loads(file.read_text())
            key = (family, row["index"])
            if key not in expected:
                raise AssertionError(f"unexpected case {key}")
            if any(row.get(name) != value for name, value in expected[key].items()):
                raise AssertionError(f"design mismatch {key}")
            rows.append(row)
    if len(rows) != len(expected) or {(r["family"][:2], r["index"]) for r in rows} != set(expected):
        raise AssertionError(f"incomplete or duplicate recovery {len(rows)}/{len(expected)}")
    status = Counter(row["status"] for row in rows)
    errors = Counter(row.get("error") for row in rows if row.get("error"))
    completed_v3 = [row for row in rows if row["family"] == "v3_film_mass_screen" and row["status"] == "COMPLETED_V3_SCREEN_NOT_FIELD_VALIDATED"]
    v3_residual = max((abs(row["energy_residual_J"]) for row in completed_v3), default=None)
    terminal_reasons = Counter((row.get("terminal") or {}).get("reason", "none") for row in completed_v3)
    audit = {
        "status": "RECOVERED_AND_DESIGN_MANIFEST_AUDITED_NOT_FIELD_VALIDATED",
        "expected_conditions": len(expected), "recovered_conditions": len(rows),
        "status_counts": dict(status), "error_counts": dict(errors),
        "completed_v3_max_abs_energy_residual_J": v3_residual,
        "v3_event_located_scope_withheld_count": sum(row.get("scope_withheld") is True for row in completed_v3),
        "v3_terminal_reason_counts": dict(terminal_reasons),
        "remote_manifest_matches_submission": True,
        "remote_terminal_files": len(list(output.glob("terminal_*.json"))),
        "remote_nonempty_stderr_files": [file.name for file in output.glob("pbs_*.err") if file.stat().st_size],
        "archive_sha256": archive_sha,
        "scope": design["scope"],
        "physical_validation": False,
        "wet_air_or_fog_model": False,
        "Stefan_heat_transfer_validation": False,
        "field_or_PSS_qualification": False,
    }
    (output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
