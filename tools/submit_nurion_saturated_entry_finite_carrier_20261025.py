"""Immutable NuRION numerical-control screen for exact saturated entry only."""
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
OUT = ROOT / "outputs" / "nurion-saturated-entry-finite-carrier-20261025"
REMOTE = "/scratch/r1021a02/ress_saturated_entry_finite_carrier_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def cases() -> list[dict]:
    rows = []
    # 1 atm is deliberately fixed: this is the actual saturated-flash
    # interface pressure currently evidenced locally, not a pressure-wave scan.
    for diameter, air_mass, gas_temperature, horizon, dx in itertools.product(
        (2.5e-4, 5e-4, 1e-3), (1e-6, 5e-6, 2e-5), (260.0, 300.0, 340.0),
        (0.01, 0.05), (2e-3, 5e-4),
    ):
        rows.append({"index": len(rows), "pressure_Pa": 101325.0, "diameter_m": diameter,
                     "dry_air_mass_kg": air_mass, "gas_temperature_K": gas_temperature,
                     "until_s": horizon, "rtol": 2.5e-9, "max_fraction_step": dx})
    return rows


WORKER = r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'candidate'))
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference,SaturatedEntryScopeError
DESIGN=json.loads((HERE/'design.json').read_text())
MANIFEST=json.loads((HERE/'manifest.json').read_text())
assert hashlib.sha256((HERE/'candidate'/'saturated_entry_finite_carrier_reference.py').read_bytes()).hexdigest()==MANIFEST['candidate/saturated_entry_finite_carrier_reference.py']
def run(item):
 out=dict(**item,entry_temperature_rule='exact Tsat(P), no nudge',explicit_carrier_air_input=True,
          carrier_air_mass_predicted=False,water_mass_kg=0.,physical_validation=False,recipient_qualified=False,
          mixture_EOS_or_VLE_validated=False,pressure_dynamics_modelled=False)
 try:
  model=SaturatedEntryFiniteCarrierReference(pressure_Pa=item['pressure_Pa'],diameter_m=item['diameter_m'],dry_air_mass_kg=item['dry_air_mass_kg'],gas_temperature_K=item['gas_temperature_K'])
  result=model.run(until_s=item['until_s'],rtol=item['rtol'],max_fraction_step=item['max_fraction_step'])
  final=result['final'];out.update(status=result['status'],terminal_reason=result['terminal_reason'],final=final,total_enthalpy_residual_J=result['total_enthalpy_residual_J'],total_enthalpy_residual_normalized=result['total_enthalpy_residual_normalized'],accepted_fraction_steps=result['accepted_fraction_steps'],temperature_nudge_applied=result['temperature_nudge_applied'])
  out['invariants_pass']=result['status'].startswith('COMPLETED') and not result['temperature_nudge_applied'] and abs(result['total_enthalpy_residual_J'])<=1e-8 and final['dry_air_mass_kg']==item['dry_air_mass_kg']
 except SaturatedEntryScopeError as exc:out.update(status='WITHHELD_SATURATED_ENTRY_SCOPE',reason=str(exc),invariants_pass=False)
 except Exception as exc:out.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(exc),traceback=traceback.format_exc(),invariants_pass=False)
 (HERE/f'case_{item["index"]:04d}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');return out
if __name__=='__main__':
 shard=int(sys.argv[1]);count=int(sys.argv[2]);items=[i for i in DESIGN['cases'] if i['index']%count==shard]
 with ProcessPoolExecutor(max_workers=32) as exe: rows=[f.result() for f in as_completed([exe.submit(run,i) for i in items])]
 (HERE/f'terminal_{shard:02d}.json').write_text(json.dumps({'shard':shard,'rows':rows},indent=2)+'\n')
'''


def job(shard: int, count: int) -> bytes:
    return f'''#!/bin/bash
#PBS -N satcar_{shard}
#PBS -q normal
#PBS -A inhouse
#PBS -l select=1:ncpus=64:mpiprocs=1:ompthreads=1
#PBS -l walltime=02:00:00
#PBS -o {REMOTE}/pbs_{shard}.out
#PBS -e {REMOTE}/pbs_{shard}.err
set -euo pipefail
cd {REMOTE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PYTHON} -B worker.py {shard} {count}
'''.encode()


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    OUT.mkdir(parents=True)
    candidate = ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025" / "saturated_entry_finite_carrier_reference.py"
    design = {"cases": cases(), "scope": "Exact 1-atm saturated entry, explicit finite dry carrier, numerical/conservation screen only; no carrier allocation prediction, water, condensation, NH3-air mixture EOS/VLE, nozzle, pressure dynamics, plume, PSS handoff, recipient, or physical-validation claim."}
    files = {"candidate/saturated_entry_finite_carrier_reference.py": candidate.read_bytes(),
             "worker.py": WORKER.encode(), "design.json": json.dumps(design, indent=2).encode()}
    for shard in range(6): files[f"job_{shard}.pbs"] = job(shard, 6)
    files["manifest.json"] = json.dumps({name: sha(raw) for name, raw in files.items()}, indent=2).encode()
    for name in ("design.json", "worker.py", "manifest.json"): (OUT / name).write_bytes(files[name])
    bundle = io.BytesIO()
    with tarfile.open(fileobj=bundle, mode="w:gz") as archive:
        for name, raw in files.items():
            info=tarfile.TarInfo(name);info.size=len(raw);archive.addfile(info,io.BytesIO(raw))
    deployed=subprocess.run(SSH+[f"mkdir {REMOTE} && tar -xzf - -C {REMOTE}"],input=bundle.getvalue(),capture_output=True,timeout=90)
    if deployed.returncode: raise RuntimeError(deployed.stderr.decode(errors="replace"))
    submitted=[]
    for shard in range(6):
        result=subprocess.run(SSH+[f"bash -n {REMOTE}/job_{shard}.pbs && cd {REMOTE} && qsub job_{shard}.pbs"],capture_output=True,timeout=90)
        if result.returncode: raise RuntimeError(result.stderr.decode(errors="replace"))
        match=re.findall(rb"\b\d+\.pbs\b",result.stdout)
        if not match: raise RuntimeError(f"unrecognized qsub response: {result.stdout!r}")
        submitted.append({"shard":shard,"job_id":match[-1].decode()})
    audit={"remote":REMOTE,"jobs":submitted,"conditions":len(design['cases']),"requested_cores":6*64,"source_sha256":sha(files['candidate/saturated_entry_finite_carrier_reference.py']),"immutable_snapshot":True,"scope":design['scope']}
    (OUT/"submission.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
