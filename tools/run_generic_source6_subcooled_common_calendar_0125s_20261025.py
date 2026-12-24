"""One designed-source subcooled 0.125 s endpoint with a timestep control."""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
OUT = ROOT / "outputs" / os.environ.get("SUBCOOLED_COMMON_CALENDAR_AUDIT_NAME", "generic-source6-subcooled-common-calendar-0125s-20261025")
sys.path[:0] = [str(ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025"), str(SOURCE / "tools")]

from check_conservative_flash_partition_20261025 import packet
from conservative_flash_partition_20261025 import partition
from finite_carrier_entry_dispatch_v1 import FiniteCarrierEntry, dispatch_finite_carrier_entry
from subcooled_common_calendar_endpoint_v1 import evaluate_subcooled_common_calendar_endpoint


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    if OUT.exists():
        raise RuntimeError(f"refusing to overwrite existing snapshot: {OUT}")
    OUT.mkdir(parents=True)
    source = SOURCE / "results" / "ress_revision_20261024" / "dense_source_bins6_root_20261025" / "source_bins.npz"
    with np.load(source) as z:
        edges = z["edges_s"]
        bins = partition(packet(edges.tolist(), z["ammonia_mass_kg"].tolist(), z["stagnation_energy_J"].tolist()),
                         pressure_Pa=101325., liquid_capture_fraction=.5, remaining_kinetic_J_kg=0.)["bins"]
    index = next(i for i, row in enumerate(bins) if row["entrained_liquid_kg"] > 0.)
    row = bins[index]
    entry = FiniteCarrierEntry(pressure_Pa=101325., liquid_temperature_K=row["temperature_K"],
                               liquid_specific_enthalpy_J_kg=row["entrained_liquid_enthalpy_J"] / row["entrained_liquid_kg"],
                               diameter_m=200e-6, dry_air_mass_kg=1e-7, carrier_gas_temperature_K=300.,
                               primary_vapour_nh3_mass_kg=row["vapour_kg"], primary_vapour_enthalpy_J=row["vapour_enthalpy_J"])
    admission = dispatch_finite_carrier_entry(entry)
    runs = []
    for label, dt in (("coarse", 1e-3), ("refined", 2.5e-4), ("tighter_probe", 6.25e-5)):
        # Dispatch constructs a mutable carrier model, so repeat admission.
        endpoint = evaluate_subcooled_common_calendar_endpoint(
            admission=dispatch_finite_carrier_entry(entry), generation_start_time_s=float(edges[index]),
            generation_end_time_s=float(edges[index+1]), calendar_time_s=.125, maximum_dt_s=dt)
        result = endpoint.pop("finite_carrier_result", {})
        runs.append({"label": label, "maximum_dt_s": dt, **endpoint,
                     "rejected_step_attempts": result.get("rejected_step_attempts"),
                     "step_count": len(result.get("rows", []))})
    coarse, refined, tighter = runs
    audit = {"status": "GENERIC_DESIGNED_SOURCE6_SUBCOOLED_COMMON_CALENDAR_NUMERICAL_COMPARISON_NOT_CONVERGENCE_QUALIFIED",
             "source_bins_file": str(source), "source_bins_sha256": _sha(source), "source_bin_index": index,
             "generation_interval_s": [float(edges[index]), float(edges[index+1])],
             "calendar_time_s": .125, "declared_diameter_m": entry.diameter_m,
             "declared_dry_air_mass_kg": entry.dry_air_mass_kg, "declared_air_temperature_K": entry.carrier_gas_temperature_K,
             "entry_status": admission["status"], "entry_route": admission.get("route"),
             "physical_settings": 1, "timestep_numerical_controls": 2, "tighter_probe": 1, "runs": runs,
             "phase_label_equal": coarse.get("status") == refined.get("status"),
             "liquid_mass_relative_difference": abs(coarse["final"]["liquid_mass_kg"]-refined["final"]["liquid_mass_kg"])/max(abs(coarse["final"]["liquid_mass_kg"]),abs(refined["final"]["liquid_mass_kg"]),1e-30),
             "all_clock_exact_completed_controls": all(abs(run["final"]["time_s"]-run["cohort_age_s"]) <= 1e-9*max(run["cohort_age_s"],1.) for run in (coarse, refined)),
             "all_mass_and_phase_H_finite_completed_controls": all(np.isfinite(run["nh3_phase_mass_residual_kg"]) and np.isfinite(run["phase_reference_enthalpy_residual_J"]) for run in (coarse, refined)),
             "tighter_probe_status": tighter["status"],
             "timestep_convergence_qualified": False,
             "recipient_qualified": False, "physical_validation": False,
             "scope": "One generic designed-source bin and declared carrier condition, with timestep comparison only. The tighter probe is retained if withheld; no convergence claim, source scaling, plume, recipient, or field validation."}
    (OUT / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps({k: v for k, v in audit.items() if k != "runs"}, indent=2))


if __name__ == "__main__":
    main()
