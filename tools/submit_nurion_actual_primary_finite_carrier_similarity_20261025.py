"""Immutable actual-source finite-carrier / diameter-similarity screen.

This is distinct from the root's source-bin transient campaign.  It preserves
the flash primary-vapour and entrained-liquid ledgers, but varies only explicit
air/liquid ratios, unit-droplet diameters, tail thresholds, and numerical
controls to test this candidate's declared no-slip similarity.
"""
from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import re

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SOURCE_ROOT = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
OUT = ROOT / "outputs" / "nurion-actual-primary-finite-carrier-similarity-20261025"
REMOTE = "/scratch/r1021a02/ress_actual_primary_finite_carrier_similarity_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def source_states() -> tuple[list[dict], dict[str, str]]:
    sys.path.insert(0, str(SOURCE_ROOT / "tools"))
    from conservative_flash_partition_20261025 import partition
    from check_conservative_flash_partition_20261025 import packet
    source_hashes, rows = {}, []
    folder = SOURCE_ROOT / "results" / "ress_revision_20261024" / "structured_implicit_600s_20261025"
    for family in ("cold", "warm"):
        for pipe_diameter in (100, 60):
            path = folder / f"{family}_D{pipe_diameter}_fine_bins.npz"
            source_hashes[str(path.relative_to(SOURCE_ROOT))] = sha(path.read_bytes())
            with np.load(path) as data:
                source_packet = packet(data["edges_s"].tolist(), data["ammonia_mass_kg"].tolist(), data["stagnation_energy_J"].tolist())
            bins = partition(source_packet, pressure_Pa=101325.0, liquid_capture_fraction=0.5,
                             remaining_kinetic_J_kg=0.0)["bins"]
            for index in (0, len(bins) // 2, len(bins) - 1):
                row = bins[index]
                if row["entrained_liquid_kg"] <= 0 or row["vapour_kg"] < 0:
                    raise ValueError("selected actual source bin cannot form finite carrier")
                rows.append({"source_family": family, "source_pipe_diameter_mm": pipe_diameter,
                             "source_bin": index, "source_temperature_K": row["temperature_K"],
                             "entrained_liquid_kg": row["entrained_liquid_kg"],
                             "entrained_liquid_specific_enthalpy_J_kg": row["entrained_liquid_enthalpy_J"] / row["entrained_liquid_kg"],
                             "primary_to_entrained_liquid_mass_ratio": row["vapour_kg"] / row["entrained_liquid_kg"],
                             "primary_vapour_specific_enthalpy_J_kg": (row["vapour_enthalpy_J"] / row["vapour_kg"] if row["vapour_kg"] else 0.0),
                             "capture_fraction": 0.5, "remaining_kinetic_J_kg": 0.0})
    return rows, source_hashes


def cases() -> tuple[list[dict], dict[str, str]]:
    states, hashes = source_states()
    rows = []
    # t_ref/d_ref^2 is fixed.  This is the candidate's internal no-slip
    # similarity test, not a physical scale-up law.
    for state in states:
        for ratio in (0.2, 2.0, 20.0, 200.0):
            for diameter in (20e-6, 200e-6, 1000e-6):
                for epsilon in (1e-6, 1e-8):
                    for label, rtol, dx in (("coarse", 2.5e-8, 2e-3), ("fine", 2.5e-10, 5e-4)):
                        until_s = 0.02 * (diameter / 200e-6) ** 2
                        rows.append({"index": len(rows), **state,
                                     "air_to_initial_liquid_mass_ratio": ratio,
                                     "diameter_m": diameter, "until_s": until_s,
                                     "dimensionless_time_s_m2": until_s / diameter ** 2,
                                     "tail_liquid_fraction": epsilon,
                                     "precision_label": label, "rtol": rtol,
                                     "max_fraction_step": dx, "pressure_Pa": 101325.0,
                                     "air_reference_temperature_K": 300.0})
    return rows, hashes


WORKER = r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'candidate'))
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference,SaturatedEntryScopeError
DESIGN=json.loads((HERE/'design.json').read_text()); MANIFEST=json.loads((HERE/'manifest.json').read_text())
assert hashlib.sha256((HERE/'candidate'/'saturated_entry_finite_carrier_reference.py').read_bytes()).hexdigest()==MANIFEST['candidate/saturated_entry_finite_carrier_reference.py']
def run(item):
 out=dict(**item, explicit_air_mass_ratio_condition=True, carrier_air_mass_predicted=False,
          water_mass_kg=0., physical_validation=False, recipient_qualified=False,
          source_primary_vapour_preserved=True, source_captured_liquid_excluded=True,
          similarity_claim='candidate-internal no-slip similarity only')
 try:
  scaffold=SaturatedEntryFiniteCarrierReference(pressure_Pa=item['pressure_Pa'],diameter_m=item['diameter_m'],dry_air_mass_kg=1e-12,gas_temperature_K=item['air_reference_temperature_K'])
  m0=scaffold.initial_liquid_mass_kg; ma=item['air_to_initial_liquid_mass_ratio']*m0; mg0=item['primary_to_entrained_liquid_mass_ratio']*m0
  model=SaturatedEntryFiniteCarrierReference(pressure_Pa=item['pressure_Pa'],diameter_m=item['diameter_m'],dry_air_mass_kg=ma,gas_temperature_K=item['air_reference_temperature_K'],initial_primary_vapour_nh3_mass_kg=mg0,initial_primary_vapour_enthalpy_J=mg0*item['primary_vapour_specific_enthalpy_J_kg'])
  result=model.run(until_s=item['until_s'],rtol=item['rtol'],max_fraction_step=item['max_fraction_step'],tail_liquid_fraction=item['tail_liquid_fraction'])
  out.update(status=result['status'],terminal_reason=result['terminal_reason'],initial=result['initial'],final=result.get('final'),tail=result.get('tail'),total_enthalpy_residual_J=result.get('total_enthalpy_residual_J'),total_enthalpy_residual_normalized=result.get('total_enthalpy_residual_normalized'),final_bulk_gas_saturation_margin_Pa=result.get('final_bulk_gas_saturation_margin_Pa'),initial_gas_enthalpy_root_residual_J=model.initial_gas_enthalpy_root_residual_J)
  out['initial_liquid_mass_kg']=m0;out['initial_dry_air_mass_kg']=ma;out['initial_primary_vapour_mass_kg']=mg0
  out['initial_mass_ratios']={'air_over_liquid':ma/m0,'primary_over_liquid':mg0/m0}
  out['invariants_pass']=result['status'].startswith('COMPLETED') and abs(result.get('total_enthalpy_residual_J',float('inf'))) <= 1e-8
 except SaturatedEntryScopeError as exc:
  out.update(status='WITHHELD_FINITE_CARRIER_SCOPE',terminal_reason=str(exc),invariants_pass=False)
 except Exception as exc:
  out.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(exc),traceback=traceback.format_exc(),invariants_pass=False)
 (HERE/f'case_{item["index"]:04d}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');return out
if __name__=='__main__':
 shard,count=int(sys.argv[1]),int(sys.argv[2]); selected=[r for r in DESIGN['cases'] if r['index']%count==shard]
 with ProcessPoolExecutor(max_workers=32) as ex: rows=[f.result() for f in as_completed([ex.submit(run,r) for r in selected])]
 (HERE/f'terminal_{shard:02d}.json').write_text(json.dumps({'shard':shard,'rows':rows},indent=2,allow_nan=False)+'\n')
'''


def job(shard: int, count: int) -> bytes:
    return f'''#!/bin/bash
#PBS -N fcsim_{shard}
#PBS -q normal
#PBS -A inhouse
#PBS -l select=1:ncpus=64:mpiprocs=1:ompthreads=1
#PBS -l walltime=04:00:00
#PBS -o {REMOTE}/pbs_{shard}.out
#PBS -e {REMOTE}/pbs_{shard}.err
set -euo pipefail
cd {REMOTE}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
{PYTHON} -B worker.py {shard} {count}
'''.encode()


def main() -> None:
    rows, source_hashes = cases()
    candidate = ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025" / "saturated_entry_finite_carrier_reference.py"
    design = {"cases": rows, "source_sha256": source_hashes,
              "scope": "Actual flash primary/entrained state ratios with explicit air ratios and no-slip diameter-similarity numerical controls only; no entrainment prediction, condensation closure, field validation, PSS handoff, or general physical size law."}
    files={"candidate/saturated_entry_finite_carrier_reference.py":candidate.read_bytes(),"worker.py":WORKER.encode(),"design.json":json.dumps(design,indent=2).encode()}
    for shard in range(18): files[f"job_{shard}.pbs"]=job(shard,18)
    files["manifest.json"]=json.dumps({k:sha(v) for k,v in files.items()},indent=2).encode()
    if OUT.exists():
        expected = {name: files[name] for name in ("design.json", "worker.py", "manifest.json")}
        if any(not (OUT / name).exists() or (OUT / name).read_bytes() != raw for name, raw in expected.items()):
            raise RuntimeError("existing local submission snapshot differs; refusing to resume")
    else:
        OUT.mkdir(parents=True)
        for name in ("design.json","worker.py","manifest.json"): (OUT/name).write_bytes(files[name])
    bundle=io.BytesIO()
    with tarfile.open(fileobj=bundle,mode="w:gz") as archive:
        for name,raw in files.items():
            info=tarfile.TarInfo(name);info.size=len(raw);archive.addfile(info,io.BytesIO(raw))
    deployed=subprocess.run(SSH+[f"mkdir -p {REMOTE} && tar -xzf - -C {REMOTE}"],input=bundle.getvalue(),capture_output=True,timeout=120)
    if deployed.returncode: raise RuntimeError(deployed.stderr.decode(errors='replace'))
    existing = json.loads((OUT / "submission.json").read_text())["jobs"] if (OUT / "submission.json").exists() else []
    submitted=list(existing)
    submitted_shards={row["shard"] for row in submitted}
    for shard in range(18):
        if shard in submitted_shards: continue
        result=subprocess.run(SSH+[f"bash -n {REMOTE}/job_{shard}.pbs && cd {REMOTE} && qsub job_{shard}.pbs"],capture_output=True,timeout=120)
        if result.returncode: raise RuntimeError(result.stderr.decode(errors='replace'))
        found=re.findall(rb"\b\d+\.pbs\b",result.stdout)
        if not found: raise RuntimeError(f"unrecognised qsub output {result.stdout!r}")
        submitted.append({"shard":shard,"job_id":found[-1].decode()})
    audit={"remote":REMOTE,"jobs":submitted,"conditions":len(rows),"requested_cores":18*64,"source_sha256":source_hashes,"candidate_sha256":sha(files['candidate/saturated_entry_finite_carrier_reference.py']),"immutable_snapshot":True,"scope":design['scope']}
    (OUT/'submission.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
