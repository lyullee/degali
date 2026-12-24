"""Submit immutable dry-air v3/v4 NH3 hypothesis screens to NuRION.

The submitted matrix deliberately separates (a) v3 film-temperature /
mass-transfer-screen sensitivities from (b) v4 subcooled interface state
admission.  It does not implement humid-air absorption, fog, spray fields,
or a new Stefan heat-transfer model.  The source adaptive flash candidate is
not copied, modified, or run by this submission.
"""
from __future__ import annotations

import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import subprocess
import tarfile


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "nurion-v3v4-hypothesis-matrix-20261025"
REMOTE = "/scratch/r1021a02/ress_v3v4_hypothesis_matrix_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def v3_cases() -> list[dict]:
    rows = []
    for temperature, ambient, diameter, alpha, d_factor, velocity, stefan in itertools.product(
        (200.0, 210.0, 220.0), (260.0, 300.0, 340.0), (0.00025, 0.0005),
        (0.0, 1 / 3, 2 / 3, 1.0), (0.8, 1.0, 1.2), (0.0, 3.0),
        ("none", "abramzon_sirignano_screen"),
    ):
        rows.append({"index": len(rows), "family": "v3_film_mass_screen", "initial_temperature_K": temperature,
                     "ambient_temperature_K": ambient, "diameter_m": diameter, "film_alpha": alpha,
                     "diffusivity_factor": d_factor, "relative_velocity_m_s": velocity,
                     "stefan_correction": stefan, "until_s": 0.05, "dt_s": 0.001})
    return rows


def v4_cases() -> list[dict]:
    rows = []
    for temperature, pressure, gate in itertools.product((200.0, 210.0, 220.0, 230.0),
                                                           (101325.0, 150000.0, 200000.0),
                                                           (100.0, 1000.0, 10000.0)):
        rows.append({"index": len(rows), "family": "v4_subcooled_interface", "temperature_K": temperature,
                     "ambient_pressure_Pa": pressure, "minimum_subcooling_pressure_Pa": gate})
    return rows


WORKER = r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import hashlib, json, math
from pathlib import Path
import sys, traceback

HERE=Path(__file__).resolve().parent
for name in ('nh3_droplet_coolprop_20261025','nh3_droplet_coolprop_v2_20261025','nh3_droplet_coolprop_v3_20261025','nh3_droplet_coolprop_v4_20261025'):
    sys.path.insert(0,str(HERE/'candidates'/name))
from nh3_droplet_events_v3 import AmbientDryAir, StandardFilmNH3Droplet
from nh3_subcooled_interface import SubcooledNH3, SubcooledScopeError

DESIGN=json.loads((HERE/'design.json').read_text())
MANIFEST=json.loads((HERE/'manifest.json').read_text())
assert all(hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest for name,digest in MANIFEST.items())

def run_v3(item):
    result=dict(**item, physical_validation=False, wet_air=False, spray_or_field_validation=False,
                stefan_heat_transfer_implemented=False, diffusivity_factor_is_scenario=True)
    model=None
    try:
        ambient=AmbientDryAir(temperature_K=item['ambient_temperature_K'], pressure_Pa=101325.0,
            relative_velocity_m_s=item['relative_velocity_m_s'], diffusivity_ref_m2_s=2.8e-5*item['diffusivity_factor'])
        model=StandardFilmNH3Droplet(ambient, initial_temperature_K=item['initial_temperature_K'],
            initial_diameter_m=item['diameter_m'], film_alpha=item['film_alpha'], stefan_correction=item['stefan_correction'])
        output=model.run_with_events(until_s=item['until_s'],dt_s=item['dt_s'])
        result.update(status='COMPLETED_V3_SCREEN_NOT_FIELD_VALIDATED', terminal=output['terminal'], final=output['final'],
            energy_residual_J=output['energy_residual_J'], step_count=len(output['rows']),
            film_temperature_initial_K=model._film_temperature(), scope_withheld=output['scope_withheld'])
    except ValueError as exc:
        result.update(status='PHYSICAL_OR_CLOSURE_SCOPE_WITHHELD', error=str(exc),
            last_valid_state=asdict(model.state) if model else None)
    except Exception as exc:
        result.update(status='NUMERICAL_FAILURE_RETAINED', error=repr(exc), traceback=traceback.format_exc(),
            last_valid_state=asdict(model.state) if model else None)
    return result

def run_v4(item):
    result=dict(**item, physical_validation=False, droplet_time_integration=False, saturated_entry_supported=False,
                laplace_pressure='neglected_explicitly')
    try:
        state=SubcooledNH3.state(item['temperature_K'],item['ambient_pressure_Pa'],
            minimum_subcooling_pressure_Pa=item['minimum_subcooling_pressure_Pa'])
        result.update(status='SUBCOOLED_INTERFACE_ADMITTED_NOT_DROPLET_VALIDATED',state=state,
            subcooling_margin_Pa=item['ambient_pressure_Pa']-state['surface_saturation_pressure_Pa'])
    except SubcooledScopeError as exc:
        result.update(status='SUBCOOLED_INTERFACE_WITHHELD',error=str(exc))
    except Exception as exc:
        result.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(exc),traceback=traceback.format_exc())
    return result

def write(row):
    family=row['family']; prefix='v3' if family.startswith('v3') else 'v4'
    output=run_v3(row) if prefix=='v3' else run_v4(row)
    path=HERE/f'{prefix}_case_{row["index"]:04d}.json'
    path.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    return output

if __name__=='__main__':
    family=sys.argv[1]; shard=int(sys.argv[2]); count=int(sys.argv[3])
    rows=DESIGN[family]
    selected=[row for row in rows if row['index']%count==shard]
    with ProcessPoolExecutor(max_workers=32) as executor:
        terminal=[future.result() for future in as_completed([executor.submit(write,row) for row in selected])]
    (HERE/f'terminal_{family}_{shard:02d}.json').write_text(json.dumps({'family':family,'shard':shard,'rows':terminal},indent=2)+'\n')
'''


def pbs(*, family: str, shard: int, count: int) -> bytes:
    return f'''#!/bin/bash
#PBS -N ress_{family[:2]}_{shard}
#PBS -q normal
#PBS -A inhouse
#PBS -l select=1:ncpus=64:mpiprocs=1:ompthreads=1
#PBS -l walltime=02:00:00
#PBS -o {REMOTE}/pbs_{family}_{shard}.out
#PBS -e {REMOTE}/pbs_{family}_{shard}.err
set -euo pipefail
cd {REMOTE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PYTHON} -B worker.py {family} {shard} {count}
'''.encode()


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    OUT.mkdir(parents=True)
    source_files = {
        "candidates/nh3_droplet_coolprop_20261025/nh3_droplet_coolprop.py": ROOT / "candidates/nh3_droplet_coolprop_20261025/nh3_droplet_coolprop.py",
        "candidates/nh3_droplet_coolprop_v2_20261025/nh3_droplet_events.py": ROOT / "candidates/nh3_droplet_coolprop_v2_20261025/nh3_droplet_events.py",
        "candidates/nh3_droplet_coolprop_v3_20261025/nh3_droplet_events_v3.py": ROOT / "candidates/nh3_droplet_coolprop_v3_20261025/nh3_droplet_events_v3.py",
        "candidates/nh3_droplet_coolprop_v4_20261025/nh3_subcooled_interface.py": ROOT / "candidates/nh3_droplet_coolprop_v4_20261025/nh3_subcooled_interface.py",
    }
    files = {name: path.read_bytes() for name, path in source_files.items()}
    design = {"v3": v3_cases(), "v4": v4_cases(),
              "scope": "Dry-air v3 film/mass-transfer screen and v4 subcooled interface admission only; no wet-air, fog, spray, field, PSS, or Stefan heat-transfer claim."}
    files["design.json"] = json.dumps(design, indent=2).encode()
    files["worker.py"] = WORKER.encode()
    jobs: list[tuple[str, int, int]] = [("v3", shard, 12) for shard in range(12)] + [("v4", shard, 4) for shard in range(4)]
    for family, shard, count in jobs:
        files[f"job_{family}_{shard}.pbs"] = pbs(family=family, shard=shard, count=count)
    files["manifest.json"] = json.dumps({name: sha(raw) for name, raw in files.items()}, indent=2).encode()
    for name in ("design.json", "worker.py", "manifest.json"):
        (OUT / name).write_bytes(files[name])
    bundle = io.BytesIO()
    with tarfile.open(fileobj=bundle, mode="w:gz") as archive:
        for name, raw in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(raw)
            archive.addfile(info, io.BytesIO(raw))
    deployed = subprocess.run(SSH + [f"mkdir {REMOTE} && tar -xzf - -C {REMOTE}"], input=bundle.getvalue(), capture_output=True, timeout=60)
    if deployed.returncode:
        raise RuntimeError(deployed.stderr.decode(errors="replace"))
    submitted = []
    for family, shard, _ in jobs:
        result = subprocess.run(SSH + [f"bash -n {REMOTE}/job_{family}_{shard}.pbs && cd {REMOTE} && qsub job_{family}_{shard}.pbs"], capture_output=True, timeout=60)
        if result.returncode:
            raise RuntimeError(result.stderr.decode(errors="replace"))
        match = re.findall(rb"\b\d+\.pbs\b", result.stdout)
        if not match:
            raise RuntimeError(f"Unrecognized qsub response: {result.stdout!r}")
        submitted.append({"family": family, "shard": shard, "job_id": match[-1].decode()})
    audit = {"remote": REMOTE, "jobs": submitted, "v3_conditions": len(design["v3"]), "v4_conditions": len(design["v4"]),
             "requested_cores": len(jobs) * 64, "source_sha256": {name: sha(raw) for name, raw in files.items() if name.startswith("candidates/")},
             "immutable_snapshot": True, "root_implicit_candidate_modified_or_run": False,
             "scope": design["scope"]}
    (OUT / "submission.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
