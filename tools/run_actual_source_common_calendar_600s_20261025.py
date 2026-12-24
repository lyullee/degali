"""Compute the exact 600 s finite-carrier endpoint for the 32 late v3 rows.

The campaign is intentionally local: each cohort age is only 0.125 s because
the selected source bin spans [599.75, 600.0] s. It is a numerical endpoint
check, not a plume/recipient run.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
OUT = ROOT / "outputs" / "actual-source-common-calendar-600s-20261025"
sys.path[:0] = [str(ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025"), str(SOURCE / "tools")]

from bounded_trust_domain_integrator import run_bounded_dop853
from check_conservative_flash_partition_20261025 import packet
from common_calendar_endpoint_v1 import evaluate_common_calendar_endpoint
from conservative_flash_partition_20261025 import partition
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _source_rows():
    folder = SOURCE / "results" / "ress_revision_20261024" / "structured_implicit_600s_20261025"
    for family in ("cold", "warm"):
        for pipe_diameter in (100, 60):
            path = folder / f"{family}_D{pipe_diameter}_fine_bins.npz"
            with np.load(path) as data:
                edges = data["edges_s"]
                bins = partition(packet(edges.tolist(), data["ammonia_mass_kg"].tolist(), data["stagnation_energy_J"].tolist()),
                                 pressure_Pa=101325.0, liquid_capture_fraction=0.5,
                                 remaining_kinetic_J_kg=0.0)["bins"]
            index = len(bins) - 1
            yield {"source_family": family, "pipe_diameter_mm": pipe_diameter,
                   "source_bin": index, "source_path": str(path), "source_sha256": _sha(path),
                   "generation_start_time_s": float(edges[index]), "generation_end_time_s": float(edges[index + 1]),
                   "flash_bin": bins[index]}


def _model(row: dict, *, diameter_m: float, air_ratio: float):
    flash = row["flash_bin"]
    scaffold = SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.0, diameter_m=diameter_m,
                                                     dry_air_mass_kg=1e-12, gas_temperature_K=300.0)
    liquid = scaffold.initial_liquid_mass_kg
    primary = liquid * flash["vapour_kg"] / flash["entrained_liquid_kg"]
    return SaturatedEntryFiniteCarrierReference(
        pressure_Pa=101325.0, diameter_m=diameter_m, dry_air_mass_kg=air_ratio * liquid,
        gas_temperature_K=300.0, initial_primary_vapour_nh3_mass_kg=primary,
        initial_primary_vapour_enthalpy_J=primary * flash["vapour_enthalpy_J"] / flash["vapour_kg"],
    )


def _compact(endpoint: dict) -> dict:
    result = endpoint.pop("finite_carrier_result")
    final = endpoint.get("final")
    return {**endpoint, "final": final,
            "total_rhs_evaluations": result.get("total_rhs_evaluations"),
            "rollback_total": result.get("rollback_total"),
            "accepted_state_count": len(result.get("accepted_states", []))}


def main() -> None:
    if OUT.exists():
        raise RuntimeError(f"refusing to overwrite existing snapshot: {OUT}")
    OUT.mkdir(parents=True)
    rows = []
    for source in _source_rows():
        for air_ratio in (20.0, 200.0):
            for diameter_m in (200e-6, 1e-3):
                for tail_fraction in (1e-4, 1e-6):
                    for control, rtol, step in (("coarse", 2.5e-9, 1e-2), ("refined", 2.5e-10, 2e-3)):
                        model = _model(source, diameter_m=diameter_m, air_ratio=air_ratio)
                        endpoint = evaluate_common_calendar_endpoint(
                            model=model, generation_start_time_s=source["generation_start_time_s"],
                            generation_end_time_s=source["generation_end_time_s"], calendar_time_s=600.0,
                            rtol=rtol, initial_max_fraction_step=step, minimum_max_fraction_step=5e-8,
                            retry_limit=6, rhs_evaluation_budget=250000, tail_liquid_fraction=tail_fraction)
                        rows.append(_compact({"control": control, "rtol": rtol, "initial_max_fraction_step": step,
                                              "diameter_m": diameter_m, "air_ratio": air_ratio,
                                              "tail_liquid_fraction": tail_fraction,
                                              **{k: v for k, v in source.items() if k != "flash_bin"}, **endpoint}))
    paired = []
    keys = ("source_family", "pipe_diameter_mm", "source_bin", "air_ratio", "diameter_m", "tail_liquid_fraction")
    groups = {}
    for row in rows: groups.setdefault(tuple(row[k] for k in keys), []).append(row)
    for key, group in groups.items():
        coarse, refined = sorted(group, key=lambda r: r["control"])
        lc, lr = coarse["final"]["liquid_mass_kg"], refined["final"]["liquid_mass_kg"]
        hc, hr = coarse["phase_reference_enthalpy_residual_J"], refined["phase_reference_enthalpy_residual_J"]
        paired.append({"key": dict(zip(keys, key)), "liquid_mass_absolute_difference_kg": abs(lc - lr),
                       "liquid_mass_relative_difference": abs(lc-lr) / max(abs(lc), abs(lr), 1e-30),
                       "phase_reference_residual_difference_J": abs(hc - hr),
                       "phase_at_calendar_equal": coarse["phase_at_calendar"] == refined["phase_at_calendar"]})
    audit = {"status": "ACTUAL_SOURCE_COMMON_CALENDAR_ENDPOINT_NUMERICAL_AUDIT_NOT_RECIPIENT_QUALIFIED",
             "calendar_time_s": 600.0, "selected_source_bins": 4,
             "physical_settings": 16,
             "tail_threshold_numerical_controls": 2,
             "tail_control_endpoint_rows": 32,
             "time_refinement_controls": 2,
             "numerical_runs": len(rows), "rows": rows, "paired_refinement": paired,
             "all_status_unqualified_endpoint": all(r["status"] == "UNQUALIFIED_COMMON_CALENDAR_FINITE_CARRIER_ENDPOINT" for r in rows),
             "all_liquid_retained": all(r["phase_at_calendar"] == "LIQUID_REMAINS_AT_COMMON_CALENDAR" for r in rows),
             "max_abs_nh3_phase_mass_residual_kg": max(abs(r["nh3_phase_mass_residual_kg"]) for r in rows),
             "max_abs_phase_reference_enthalpy_residual_J": max(abs(r["phase_reference_enthalpy_residual_J"]) for r in rows),
             "max_refinement_liquid_relative_difference": max(r["liquid_mass_relative_difference"] for r in paired),
             "all_refinement_phases_equal": all(r["phase_at_calendar_equal"] for r in paired),
             "candidate_sha256": {name: _sha(ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025" / name)
                                  for name in ("saturated_entry_finite_carrier_reference.py", "bounded_trust_domain_integrator.py", "common_calendar_endpoint_v1.py")},
             "recipient_qualified": False, "physical_validation": False,
             "scope": "Exact 600 s common-clock finite-carrier state only. No receiver/plume transport, wet chemistry, condensation, interpolation, forced gas conversion, or field validation."}
    (OUT / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps({k: audit[k] for k in audit if k not in ("rows", "paired_refinement")}, indent=2))


if __name__ == "__main__":
    main()
