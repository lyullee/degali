"""Immutable actual-source finite-extinction control, separate from a 600 s risk window."""
from __future__ import annotations

import hashlib
import importlib.util
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "nurion-actual-primary-finite-carrier-extinction-20261025"
REMOTE = "/scratch/r1021a02/ress_actual_primary_finite_carrier_extinction_20261025"
PYTHON = "/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python"
SSH = ["wsl", "-d", "Fusion-Local-22.04", "--", "ssh", "-S", "/root/.cache/nbcp-nurion/master.sock", "-o", "BatchMode=yes", "r1021a02@nurion.ksc.re.kr"]


def sha(raw: bytes) -> str: return hashlib.sha256(raw).hexdigest()


def cases() -> tuple[list[dict], dict[str, str]]:
    path = ROOT / "tools" / "submit_nurion_actual_primary_finite_carrier_similarity_20261025.py"
    spec = importlib.util.spec_from_file_location("actual_similarity_source", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    states, hashes = module.source_states(); rows: list[dict] = []
    # Local preflight: nominal ratio 20 reaches ALL_GAS_HE tail for all actual
    # source states. Ratio 200 instead reaches a liquid-property boundary and
    # is deliberately not promoted to this tail-recovery matrix.
    for state in states:
        for diameter in (20e-6, 200e-6, 1000e-6):
            for epsilon in (1e-4, 1e-6):
                horizon = 20.0 * (diameter / 200e-6) ** 2
                rows.append({"index": len(rows), **state, "control_type": "all_gas_tail_recovery", "air_to_initial_liquid_mass_ratio": 20.0, "diameter_m": diameter, "tail_liquid_fraction": epsilon, "until_s": horizon, "dimensionless_horizon_s_m2": horizon / diameter ** 2, "expected_he_phase_branch": "ALL_GAS_HE", "pressure_Pa": 101325.0, "air_reference_temperature_K": 300.0, "rtol": 2.5e-9, "max_fraction_step": 5e-4, "mass_transfer_multiplier": 1.0, "heat_transfer_multiplier": 1.0})
        for ratio in (0.2, 2.0):
            rows.append({"index": len(rows), **state, "control_type": "liquid_retaining_tail_guard", "air_to_initial_liquid_mass_ratio": ratio, "diameter_m": 200e-6, "tail_liquid_fraction": 1e-6, "until_s": None, "dimensionless_horizon_s_m2": None, "expected_he_phase_branch": "LIQUID_RETAINING_HE", "pressure_Pa": 101325.0, "air_reference_temperature_K": 300.0, "rtol": None, "max_fraction_step": None, "mass_transfer_multiplier": 1.0, "heat_transfer_multiplier": 1.0})
    return rows, hashes


WORKER = r'''from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json,sys,traceback
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE/'candidate'))
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference,SaturatedEntryScopeError
DESIGN=json.loads((HERE/'design.json').read_text()); MANIFEST=json.loads((HERE/'manifest.json').read_text())
assert hashlib.sha256((HERE/'candidate'/'saturated_entry_finite_carrier_reference.py').read_bytes()).hexdigest()==MANIFEST['candidate/saturated_entry_finite_carrier_reference.py']
def build(i):
 s=SaturatedEntryFiniteCarrierReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=1e-12,gas_temperature_K=i['air_reference_temperature_K']);m0=s.initial_liquid_mass_kg;ma=i['air_to_initial_liquid_mass_ratio']*m0;mg=i['primary_to_entrained_liquid_mass_ratio']*m0
 return SaturatedEntryFiniteCarrierReference(pressure_Pa=i['pressure_Pa'],diameter_m=i['diameter_m'],dry_air_mass_kg=ma,gas_temperature_K=i['air_reference_temperature_K'],initial_primary_vapour_nh3_mass_kg=mg,initial_primary_vapour_enthalpy_J=mg*i['primary_vapour_specific_enthalpy_J_kg'],mass_transfer_multiplier=i['mass_transfer_multiplier'],heat_transfer_multiplier=i['heat_transfer_multiplier']),m0,ma,mg
def run(i):
 o=dict(**i,explicit_air_mass_ratio_condition=True,carrier_air_mass_predicted=False,water_mass_kg=0.,physical_validation=False,recipient_qualified=False,source_primary_vapour_preserved=True,source_captured_liquid_excluded=True,nominal_transfer_multipliers=True)
 try:
  m,m0,ma,mg=build(i);phase=m.homogeneous_equilibrium_phase_branch();o.update(he_phase_branch=phase['phase_branch'],he_phase_detail=phase,initial_liquid_mass_kg=m0,initial_dry_air_mass_kg=ma,initial_primary_vapour_mass_kg=mg,initial_mass_ratios={'air_over_liquid':ma/m0,'primary_over_liquid':mg/m0},initial_gas_enthalpy_root_residual_J=m.initial_gas_enthalpy_root_residual_J)
  if phase['phase_branch']!=i['expected_he_phase_branch']:raise AssertionError('unexpected HE phase branch')
  if i['control_type']=='liquid_retaining_tail_guard':
   try:m._finite_extinction_tail(1.-i['tail_liquid_fraction'],[m.tsat_K,0.,m.gas_temperature0_K])
   except SaturatedEntryScopeError as e:o.update(status='COMPLETED_LIQUID_RETAINING_HE_TAIL_GUARD_NOT_PHYSICALLY_VALIDATED',terminal_reason=str(e),tail_guard_rejected=str(e)=='WITHHELD_TAIL_CONFLICTS_LIQUID_RETAINING_HE_BRANCH',invariants_pass=str(e)=='WITHHELD_TAIL_CONFLICTS_LIQUID_RETAINING_HE_BRANCH')
   else:raise AssertionError('liquid-retaining HE tail was admitted')
  else:
   r=m.run(until_s=i['until_s'],rtol=i['rtol'],max_fraction_step=i['max_fraction_step'],tail_liquid_fraction=i['tail_liquid_fraction']);o.update(status=r['status'],terminal_reason=r['terminal_reason'],initial=r['initial'],final=r.get('final'),tail=r.get('tail'),total_enthalpy_residual_J=r.get('total_enthalpy_residual_J'),total_enthalpy_residual_normalized=r.get('total_enthalpy_residual_normalized'),final_bulk_gas_saturation_margin_Pa=r.get('final_bulk_gas_saturation_margin_Pa'));o['invariants_pass']=r['status'].startswith('COMPLETED_FINITE_LIQUID_EXTINCTION') and bool(r.get('tail')) and abs(r.get('total_enthalpy_residual_J',float('inf')))<=1e-8
 except SaturatedEntryScopeError as e:o.update(status='WITHHELD_FINITE_CARRIER_SCOPE',terminal_reason=str(e),invariants_pass=False)
 except Exception as e:o.update(status='NUMERICAL_FAILURE_RETAINED',error=repr(e),traceback=traceback.format_exc(),invariants_pass=False)
 (HERE/f'case_{i["index"]:04d}.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');return o
if __name__=='__main__':
 shard,count=int(sys.argv[1]),int(sys.argv[2]);selected=[r for r in DESIGN['cases'] if r['index']%count==shard]
 with ProcessPoolExecutor(max_workers=32) as ex:rows=[f.result() for f in as_completed([ex.submit(run,r) for r in selected])]
 (HERE/f'terminal_{shard:02d}.json').write_text(json.dumps({'shard':shard,'rows':rows},indent=2,allow_nan=False)+'\n')
'''


def job(shard: int, count: int) -> bytes:
    return f'''#!/bin/bash
#PBS -N fcext_{shard}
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
    rows, hashes = cases(); candidate = ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025" / "saturated_entry_finite_carrier_reference.py"; count = 3
    scope = "Actual-source nominal-multiplier finite-extinction component control; long horizons are separate from the 600 s risk window. All-gas ratio 20 recovers actual tails and d^2 event times; liquid-retaining HE rows are mandatory pre-tail rejection controls. No validation, entrainment prediction, condensation, mixture EOS/VLE, or recipient handoff."
    design={"cases":rows,"source_sha256":hashes,"scope":scope};files={"candidate/saturated_entry_finite_carrier_reference.py":candidate.read_bytes(),"worker.py":WORKER.encode(),"design.json":json.dumps(design,indent=2).encode()}
    for shard in range(count):files[f'job_{shard}.pbs']=job(shard,count)
    files['manifest.json']=json.dumps({n:sha(v) for n,v in files.items()},indent=2).encode()
    if OUT.exists():
        if any(not (OUT/n).exists() or (OUT/n).read_bytes()!=files[n] for n in ('design.json','worker.py','manifest.json')):raise RuntimeError('existing local snapshot differs; refusing to resume')
    else:
        OUT.mkdir(parents=True)
        for n in ('design.json','worker.py','manifest.json'):(OUT/n).write_bytes(files[n])
    b=io.BytesIO()
    with tarfile.open(fileobj=b,mode='w:gz') as a:
        for n,v in files.items():info=tarfile.TarInfo(n);info.size=len(v);a.addfile(info,io.BytesIO(v))
    d=subprocess.run(SSH+[f'mkdir -p {REMOTE} && tar -xzf - -C {REMOTE}'],input=b.getvalue(),capture_output=True,timeout=120)
    if d.returncode:raise RuntimeError(d.stderr.decode(errors='replace'))
    submitted=json.loads((OUT/'submission.json').read_text())['jobs'] if (OUT/'submission.json').exists() else [];known={x['shard'] for x in submitted}
    for shard in range(count):
        if shard in known:continue
        r=subprocess.run(SSH+[f'bash -n {REMOTE}/job_{shard}.pbs && cd {REMOTE} && qsub job_{shard}.pbs'],capture_output=True,timeout=120)
        if r.returncode:raise RuntimeError(r.stderr.decode(errors='replace'))
        found=re.findall(rb'\b\d+\.pbs\b',r.stdout)
        if not found:raise RuntimeError(f'unrecognised qsub output {r.stdout!r}')
        submitted.append({'shard':shard,'job_id':found[-1].decode()})
    audit={"remote":REMOTE,"jobs":submitted,"conditions":len(rows),"requested_cores":count*64,"candidate_sha256":sha(files['candidate/saturated_entry_finite_carrier_reference.py']),"source_sha256":hashes,"immutable_snapshot":True,"scope":scope};(OUT/'submission.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
