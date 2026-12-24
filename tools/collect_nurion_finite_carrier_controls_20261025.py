"""Read-only recovery and integrity audit for finite-carrier controls."""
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
BASE = ROOT / "outputs" / "nurion-finite-carrier-controls-20261025"
REMOTE = "/scratch/r1021a02/ress_finite_carrier_controls_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def main() -> None:
    tag = sys.argv[1]
    if not tag.isalnum():
        raise ValueError("tag must be alphanumeric")
    output = BASE / f"snapshot_{tag}"
    output.mkdir()
    code = f'''from pathlib import Path
import sys,tarfile
p=Path({REMOTE!r})
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as archive:
    files=(list(p.glob('finite_carrier_matrix_case_*.json'))+list(p.glob('finite_carrier_timestep_case_*.json'))+
           list(p.glob('terminal_*.json'))+list(p.glob('pbs_*.out'))+list(p.glob('pbs_*.err'))+
           [p/'design.json',p/'manifest.json'])
    for file in sorted(files):
        if file.exists(): archive.add(file,arcname=file.name,recursive=False)
'''
    fetched = subprocess.run(SSH + [f"{PYTHON} -"], input=code.encode(), capture_output=True, timeout=180)
    if fetched.returncode:
        raise RuntimeError(fetched.stderr.decode(errors="replace"))
    archive_sha = hashlib.sha256(fetched.stdout).hexdigest()
    (output / "snapshot.tar.gz").write_bytes(fetched.stdout)
    with tarfile.open(fileobj=io.BytesIO(fetched.stdout), mode="r:gz") as archive:
        archive.extractall(output, filter="data")
    design = json.loads((BASE / "design.json").read_text())
    if json.loads((BASE / "manifest.json").read_text()) != json.loads((output / "manifest.json").read_text()):
        raise AssertionError("remote immutable manifest differs from submitted snapshot")
    expected = {(family, row["index"]): row for family, family_rows in design.items()
                if isinstance(family_rows, list) for row in family_rows}
    rows = []
    for family, pattern in (("finite_carrier_matrix", "finite_carrier_matrix_case_*.json"),
                            ("finite_carrier_timestep", "finite_carrier_timestep_case_*.json")):
        for file in sorted(output.glob(pattern)):
            row = json.loads(file.read_text())
            expected_row = expected.get((family, row["index"]))
            if expected_row is None or any(row.get(key) != value for key, value in expected_row.items()):
                raise AssertionError(f"unexpected or mismatched result {file.name}")
            rows.append(row)
    if len(rows) != len(expected) or {(row["family"], row["index"]) for row in rows} != set(expected):
        raise AssertionError(f"incomplete or duplicate recovery: {len(rows)}/{len(expected)}")
    statuses = Counter(row["status"] for row in rows)
    complete = [row for row in rows if row["status"].startswith("COMPLETED")]
    failed_invariants = [row["index"] for row in complete if not row.get("control_invariants_pass")]
    audit = {
        "status": "RECOVERED_AND_DESIGN_MANIFEST_AUDITED_NOT_PHYSICALLY_VALIDATED",
        "expected_conditions": len(expected), "recovered_conditions": len(rows),
        "status_counts": dict(statuses), "completed_conditions": len(complete),
        "completed_max_abs_enthalpy_residual_J": max((abs(row["total_enthalpy_residual_J"]) for row in complete), default=None),
        "completed_max_abs_vapour_mass_balance_residual_kg": max((abs(row["vapor_mass_balance_residual_kg"]) for row in complete), default=None),
        "completed_max_abs_dry_air_balance_residual_kg": max((abs(row["dry_air_mass_balance_residual_kg"]) for row in complete), default=None),
        "completed_invariant_failures": failed_invariants,
        "remote_manifest_matches_submission": True,
        "nonempty_stderr_files": [file.name for file in output.glob("pbs_*.err") if file.stat().st_size],
        "archive_sha256": archive_sha, "scope": design["scope"],
        "physical_validation": False, "recipient_qualified": False,
    }
    (output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
