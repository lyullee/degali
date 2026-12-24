"""Re-audit the preserved v1 common-calendar matrix with v2 admission guards."""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

from run_actual_source_common_calendar_600s_20261025 import ROOT, _model, _sha, _source_rows

OUT = ROOT / "outputs" / os.environ.get("COMMON_CALENDAR_AUDIT_NAME", "actual-source-common-calendar-600s-v2-20261025")

from common_calendar_endpoint_v2 import evaluate_common_calendar_endpoint_v2


def _compact(endpoint: dict) -> dict:
    result = endpoint.pop("finite_carrier_result")
    return {**endpoint, "total_rhs_evaluations": result.get("total_rhs_evaluations"),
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
                        endpoint = evaluate_common_calendar_endpoint_v2(
                            model=_model(source, diameter_m=diameter_m, air_ratio=air_ratio),
                            generation_start_time_s=source["generation_start_time_s"],
                            generation_end_time_s=source["generation_end_time_s"], calendar_time_s=600.0,
                            rtol=rtol, initial_max_fraction_step=step, minimum_max_fraction_step=5e-8,
                            retry_limit=6, rhs_evaluation_budget=250000, tail_liquid_fraction=tail_fraction)
                        rows.append(_compact({"control": control, "rtol": rtol, "initial_max_fraction_step": step,
                                              "diameter_m": diameter_m, "air_ratio": air_ratio,
                                              "tail_liquid_fraction": tail_fraction,
                                              **{k: v for k, v in source.items() if k != "flash_bin"}, **endpoint}))
    keys = ("source_family", "pipe_diameter_mm", "source_bin", "air_ratio", "diameter_m", "tail_liquid_fraction")
    groups = {}
    for row in rows: groups.setdefault(tuple(row[k] for k in keys), []).append(row)
    paired = []
    for key, group in groups.items():
        coarse, refined = sorted(group, key=lambda r: r["control"])
        lc, lr = coarse["final"]["liquid_mass_kg"], refined["final"]["liquid_mass_kg"]
        hc, hr = coarse["phase_reference_enthalpy_residual_J"], refined["phase_reference_enthalpy_residual_J"]
        paired.append({"key": dict(zip(keys, key)), "liquid_mass_absolute_difference_kg": abs(lc-lr),
                       "liquid_mass_relative_difference": abs(lc-lr)/max(abs(lc),abs(lr),1e-30),
                       "phase_reference_residual_difference_J": abs(hc-hr),
                       "phase_at_calendar_equal": coarse["phase_at_calendar"] == refined["phase_at_calendar"]})
    audit = {"status": "ACTUAL_SOURCE_COMMON_CALENDAR_V2_ENDPOINT_NUMERICAL_AUDIT_NOT_RECIPIENT_QUALIFIED",
             "calendar_time_s": 600.0, "physical_settings": 16, "tail_threshold_numerical_controls": 2,
             "tail_control_endpoint_rows": 32, "time_refinement_controls": 2, "numerical_runs": len(rows),
             "all_status_v2_endpoint": all(r["status"] == "UNQUALIFIED_COMMON_CALENDAR_FINITE_CARRIER_ENDPOINT_V2" for r in rows),
             "all_liquid_retained": all(r["phase_at_calendar"] == "LIQUID_REMAINS_AT_COMMON_CALENDAR" for r in rows),
             "all_mass_residuals_finite": all(math.isfinite(r["nh3_phase_mass_residual_kg"]) for r in rows),
             "all_phase_H_residuals_finite": all(math.isfinite(r["phase_reference_enthalpy_residual_J"]) for r in rows),
             "max_abs_nh3_phase_mass_residual_kg": max(abs(r["nh3_phase_mass_residual_kg"]) for r in rows),
             "max_abs_phase_reference_enthalpy_residual_J": max(abs(r["phase_reference_enthalpy_residual_J"]) for r in rows),
             "max_refinement_liquid_relative_difference": max(r["liquid_mass_relative_difference"] for r in paired),
             "all_refinement_phases_equal": all(r["phase_at_calendar_equal"] for r in paired),
             "candidate_sha256": {name: _sha(ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025" / name)
                                  for name in ("saturated_entry_finite_carrier_reference.py", "bounded_trust_domain_integrator.py", "common_calendar_endpoint_v2.py")},
             "rows": rows, "paired_refinement": paired, "recipient_qualified": False, "physical_validation": False,
             "scope": "v2 common-clock finite-carrier endpoint only; incomplete/prefix and clock-mismatched returns are withheld."}
    (OUT / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps({k: v for k, v in audit.items() if k not in ("rows", "paired_refinement")}, indent=2))


if __name__ == "__main__":
    main()
