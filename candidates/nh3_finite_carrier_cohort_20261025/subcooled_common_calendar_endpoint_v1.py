"""Clocked endpoint for an admitted subcooled dry-carrier finite cohort.

It intentionally accepts only the subcooled dispatch record and uses the
``FiniteCarrierDryNH3Drop`` state API. It never substitutes a saturated model
or a saturated-model mass-fraction history.
"""
from __future__ import annotations

import math
from typing import Callable

from finite_carrier_entry_dispatch_v1 import dispatch_finite_carrier_entry


def _close_time(value: float, target: float) -> bool:
    return math.isfinite(value) and abs(value-target) <= 1e-9*max(abs(target), 1.0)


def evaluate_subcooled_common_calendar_endpoint(*, admission: dict, generation_start_time_s: float,
                                                generation_end_time_s: float, calendar_time_s: float,
                                                maximum_dt_s: float, runner: Callable | None = None) -> dict:
    """Preserve entry H/air/primary ledgers and evaluate one absolute calendar.

    The present subcooled route admits zero source-primary vapour only. A
    non-admitted entry is reported as withheld rather than being run under a
    different route.
    """
    common = {"generation_start_time_s": generation_start_time_s, "generation_end_time_s": generation_end_time_s,
              "generation_midpoint_time_s": (generation_start_time_s+generation_end_time_s)/2.0,
              "calendar_time_s": calendar_time_s, "interpolation_applied": False,
              "forced_saturation_applied": False, "saturated_model_substitution_applied": False,
              "recipient_qualified": False, "physical_validation": False}
    if not all(math.isfinite(float(v)) for v in (generation_start_time_s, generation_end_time_s, calendar_time_s, maximum_dt_s)) or generation_start_time_s < 0 or generation_end_time_s <= generation_start_time_s or maximum_dt_s <= 0:
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_INPUT_RANGE"}
    age = calendar_time_s-common["generation_midpoint_time_s"]; common["cohort_age_s"] = age
    if age < 0:
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_BEFORE_SOURCE_GENERATION"}
    if admission.get("status") != "UNQUALIFIED_SUBCOOLED_DRY_ENTRY_ADMITTED" or admission.get("route") != "subcooled_dry_nh3_air":
        return {**common, "status": "WITHHELD_SUBCOOLED_ENTRY_NOT_ADMITTED", "entry_status": admission.get("status")}
    model = admission["model"]
    result = (runner or (lambda m, *, until_s, maximum_dt_s: m.run(until_s=until_s, maximum_dt_s=maximum_dt_s)))(model, until_s=age, maximum_dt_s=maximum_dt_s)
    final = result.get("final")
    if not str(result.get("status", "")).startswith("COMPLETED"):
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_RUNNER_NOT_COMPLETED", "finite_carrier_result": result}
    try:
        values = {k: float(final[k]) for k in ("time_s", "liquid_mass_kg", "vapour_nh3_mass_kg", "dry_air_mass_kg")}
        phase_h = float(result["total_enthalpy_residual_J"])
    except (KeyError, TypeError, ValueError):
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_PHASE_LEDGER_MISSING", "finite_carrier_result": result}
    if not all(math.isfinite(v) and v >= 0 for k, v in values.items() if k != "time_s") or not math.isfinite(phase_h):
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_CONSERVATION_NONFINITE", "finite_carrier_result": result}
    if not _close_time(values["time_s"], age):
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_FINAL_CLOCK_MISMATCH", "finite_carrier_result": result}
    nh3_residual = model.initial.liquid_mass_kg + model.initial.vapour_nh3_mass_kg-values["liquid_mass_kg"]-values["vapour_nh3_mass_kg"]
    air_residual = model.initial.dry_air_mass_kg-values["dry_air_mass_kg"]
    if not all(math.isfinite(v) for v in (nh3_residual, air_residual)):
        return {**common, "status": "WITHHELD_SUBCOOLED_COMMON_CALENDAR_CONSERVATION_NONFINITE", "finite_carrier_result": result}
    return {**common, "status": "UNQUALIFIED_SUBCOOLED_COMMON_CALENDAR_ENDPOINT",
            "route": admission["route"], "entry_liquid_enthalpy_residual_J_kg": admission["liquid_enthalpy_residual_J_kg"],
            "source_subcooling_pressure_Pa": admission["source_subcooling_pressure_Pa"], "primary_vapour_energy_preserved": admission["primary_vapour_energy_preserved"],
            "final": final, "nh3_phase_mass_residual_kg": nh3_residual, "dry_air_mass_residual_kg": air_residual,
            "phase_reference_enthalpy_residual_J": phase_h, "finite_carrier_result": result,
            "scope": "One admitted subcooled dry-carrier endpoint only; no source scaling, geometry, recipient, or validation."}
