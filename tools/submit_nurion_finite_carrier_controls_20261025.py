"""Submit an immutable, explicit-finite-carrier NH3 control matrix to NuRION.

This campaign evaluates only the new cohort candidate.  Air mass is a stated
input per case; no result is a plume, receptor, PSS-handoff, wet-air, or
physical-validation claim.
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
OUT = ROOT / "outputs" / "nurion-finite-carrier-controls-20261025"
REMOTE = "/scratch/r1021a02/ress_finite_carrier_controls_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main_matrix() -> list[dict]:
    rows = []
    # Each listed air mass is an independent, explicit scenario input.  It is
    # intentionally not calculated from droplet state, heat flux, or an
    # entrainment formula.
    for liquid_temperature, gas_temperature, diameter, dry_air_mass in itertools.product(
        (210.0, 220.0, 230.0), (260.0, 300.0, 340.0),
        (2.5e-4, 5.0e-4, 1.0e-3), (1.0e-6, 5.0e-6, 2.0e-5),
    ):
        rows.append({"index": len(rows), "family": "finite_carrier_matrix",
                     "liquid_temperature_K": liquid_temperature,
                     "gas_temperature_K": gas_temperature, "diameter_m": diameter,
                     "dry_air_mass_kg": dry_air_mass, "pressure_Pa": 101325.0,
                     "initial_vapour_nh3_mass_kg": 0.0, "until_s": 0.05,
                     "maximum_dt_s": 5e-4})
    return rows


def timestep_controls() -> list[dict]:
    rows = []
    for liquid_temperature, gas_temperature, diameter, dry_air_mass, dt in itertools.product(
        (210.0, 220.0, 230.0), (260.0, 300.0), (2.5e-4, 1.0e-3),
        (1.0e-6, 2.0e-5), (2e-3, 1e-3, 5e-4),
    ):
        rows.append({"index": len(rows), "family": "finite_carrier_timestep",
                     "liquid_temperature_K": liquid_temperature,
                     "gas_temperature_K": gas_temperature, "diameter_m": diameter,
                     "dry_air_mass_kg": dry_air_mass, "pressure_Pa": 101325.0,
                     "initial_vapour_nh3_mass_kg": 0.0, "until_s": 0.02,
                     "maximum_dt_s": dt})
    return rows


WORKER = r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import hashlib, json
from pathlib import Path
import sys, traceback

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'candidate'))
from finite_carrier_dry_nh3_air import FiniteCarrierDryNH3Drop, FiniteCarrierScopeError
DESIGN=json.loads((HERE/'design.json').read_text())
MANIFEST=json.loads((HERE/'manifest.json').read_text())
assert hashlib.sha256((HERE/'candidate'/'finite_carrier_dry_nh3_air.py').read_bytes()).hexdigest()==MANIFEST['candidate/finite_carrier_dry_nh3_air.py']

def run(item):
    out=dict(**item, explicit_carrier_air_input=True, carrier_air_mass_predicted=False,
             water_mass_kg=0.0, physical_validation=False, recipient_qualified=False,
             gas_only_PSS_handoff=False, pressure_wave_or_fixed_volume_model=False,
             mixture_EOS_or_VLE_validated=False)
    model=None
    try:
        model=FiniteCarrierDryNH3Drop(
            liquid_temperature_K=item['liquid_temperature_K'], diameter_m=item['diameter_m'],
            dry_air_mass_kg=item['dry_air_mass_kg'], gas_temperature_K=item['gas_temperature_K'],
            pressure_Pa=item['pressure_Pa'], initial_vapour_nh3_mass_kg=item['initial_vapour_nh3_mass_kg'])
        result=model.run(until_s=item['until_s'], maximum_dt_s=item['maximum_dt_s'])
        final=result.get('final',result.get('last_valid'))
        out.update(status=result['status'], reason=result.get('reason'), final=final,
                   step_count=len(result['rows']), rejected_step_attempts=result['rejected_step_attempts'])
        if result['status'].startswith('COMPLETED'):
            enthalpy=result['total_enthalpy_residual_J']
            vapor_balance=final['vapour_nh3_mass_kg']-item['initial_vapour_nh3_mass_kg']-(model.initial.liquid_mass_kg-final['liquid_mass_kg'])
            air_balance=final['dry_air_mass_kg']-item['dry_air_mass_kg']
            out.update(total_enthalpy_residual_J=enthalpy, vapor_mass_balance_residual_kg=vapor_balance,
                       dry_air_mass_balance_residual_kg=air_balance,
                       control_invariants_pass=abs(enthalpy)<=1e-8 and abs(vapor_balance)<=1e-14 and abs(air_balance)<=1e-18)
        else:
            out['control_invariants_pass']=False
    except FiniteCarrierScopeError as exc:
        out.update(status='WITHHELD_AT_INITIALIZATION',reason=str(exc),control_invariants_pass=False)
    except Exception as exc:
        out.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(exc),traceback=traceback.format_exc(),
                   last_valid_state=asdict(model.state) if model else None,control_invariants_pass=False)
    path=HERE/f'{item["family"]}_case_{item["index"]:04d}.json'
    path.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return out

if __name__=='__main__':
    family=sys.argv[1]; shard=int(sys.argv[2]); count=int(sys.argv[3])
    selected=[item for item in DESIGN[family] if item['index']%count==shard]
    with ProcessPoolExecutor(max_workers=32) as executor:
        rows=[future.result() for future in as_completed([executor.submit(run,item) for item in selected])]
    (HERE/f'terminal_{family}_{shard:02d}.json').write_text(json.dumps({'family':family,'shard':shard,'rows':rows},indent=2)+'\n')
'''


def pbs(family: str, shard: int, count: int) -> bytes:
    return f'''#!/bin/bash
#PBS -N fcar_{family[-6:]}_{shard}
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


def submit() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    OUT.mkdir(parents=True)
    source = ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025" / "finite_carrier_dry_nh3_air.py"
    files = {"candidate/finite_carrier_dry_nh3_air.py": source.read_bytes(), "worker.py": WORKER.encode()}
    design = {"finite_carrier_matrix": main_matrix(), "finite_carrier_timestep": timestep_controls(),
              "scope": "Explicit finite dry-air inputs; conservative constant-pressure enthalpy screen only. No water, condensation, mixture EOS/VLE, pressure dynamics, PSS handoff, plume, receptor, or physical-validation claim."}
    files["design.json"] = json.dumps(design, indent=2).encode()
    jobs = [("finite_carrier_matrix", shard, 9) for shard in range(9)] + [("finite_carrier_timestep", shard, 6) for shard in range(6)]
    for family, shard, count in jobs:
        files[f"job_{family}_{shard}.pbs"] = pbs(family, shard, count)
    files["manifest.json"] = json.dumps({name: digest(raw) for name, raw in files.items()}, indent=2).encode()
    for name in ("design.json", "worker.py", "manifest.json"):
        (OUT / name).write_bytes(files[name])
    bundle = io.BytesIO()
    with tarfile.open(fileobj=bundle, mode="w:gz") as archive:
        for name, raw in files.items():
            info=tarfile.TarInfo(name); info.size=len(raw); archive.addfile(info,io.BytesIO(raw))
    deployed=subprocess.run(SSH+[f"mkdir {REMOTE} && tar -xzf - -C {REMOTE}"],input=bundle.getvalue(),capture_output=True,timeout=90)
    if deployed.returncode: raise RuntimeError(deployed.stderr.decode(errors="replace"))
    submitted=[]
    for family,shard,_ in jobs:
        result=subprocess.run(SSH+[f"bash -n {REMOTE}/job_{family}_{shard}.pbs && cd {REMOTE} && qsub job_{family}_{shard}.pbs"],capture_output=True,timeout=90)
        if result.returncode: raise RuntimeError(result.stderr.decode(errors="replace"))
        found=re.findall(rb"\b\d+\.pbs\b",result.stdout)
        if not found: raise RuntimeError(f"unrecognized qsub response: {result.stdout!r}")
        submitted.append({"family":family,"shard":shard,"job_id":found[-1].decode()})
    audit={"remote":REMOTE,"jobs":submitted,"matrix_conditions":len(design['finite_carrier_matrix']),
           "timestep_conditions":len(design['finite_carrier_timestep']),"requested_cores":len(jobs)*64,
           "source_sha256":digest(files['candidate/finite_carrier_dry_nh3_air.py']),"immutable_snapshot":True,
           "scope":design['scope']}
    (OUT/"submission.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(audit,indent=2))


if __name__ == "__main__":
    submit()
