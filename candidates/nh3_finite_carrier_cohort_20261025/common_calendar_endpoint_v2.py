"""Clock- and completion-guarded v2 common-calendar finite-carrier endpoint.

This keeps v1 intact. A returned prefix is withheld even if a runner happens to
include a ``final`` mapping: the finite-carrier status must be completed and
the final clock must cover the requested cohort age.
"""
from __future__ import annotations

import math
from typing import Callable

from bounded_trust_domain_integrator import run_bounded_dop853
from common_calendar_endpoint_v1 import common_calendar_age_s


def _close_time(value: float, target: float) -> bool:
    return math.isfinite(value) and abs(value - target) <= 1e-9 * max(abs(target), 1.0)


def _withheld(common: dict, reason: str, result: dict) -> dict:
    return {**common, "status": reason, "finite_carrier_status": result.get("status"),
            "terminal_reason": result.get("terminal_reason"), "finite_carrier_result": result,
            "recipient_qualified": False, "physical_validation": False,
            "scope": "No endpoint emitted from incomplete, mismatched-clock, or nonfinite finite-carrier output."}


def evaluate_common_calendar_endpoint_v2(*, model, generation_start_time_s: float,
                                         generation_end_time_s: float, calendar_time_s: float = 600.0,
                                         runner: Callable | None = None, **runner_controls) -> dict:
    age = common_calendar_age_s(generation_start_time_s=generation_start_time_s,
                                generation_end_time_s=generation_end_time_s,
                                calendar_time_s=calendar_time_s)
    common = {"calendar_time_s": calendar_time_s, "generation_start_time_s": generation_start_time_s,
              "generation_end_time_s": generation_end_time_s,
              "generation_midpoint_time_s": (generation_start_time_s + generation_end_time_s) / 2.0,
              "cohort_age_s": age, "interpolation_applied": False,
              "forced_all_gas_applied": False, "accepted_history_state_substitution_applied": False,
              "recipient_qualified": False, "physical_validation": False}
    if age < 0.0:
        return {**common, "status": "WITHHELD_COMMON_CALENDAR_BEFORE_SOURCE_GENERATION",
                "scope": "No backward evolution or source-time reset."}
    result = (runner or run_bounded_dop853)(model, until_s=age, **runner_controls)
    if not str(result.get("status", "")).startswith("COMPLETED"):
        return _withheld(common, "WITHHELD_COMMON_CALENDAR_RUNNER_NOT_COMPLETED", result)
    final = result.get("final")
    try:
        final_time = float(final.get("time_s")) if isinstance(final, dict) else float("nan")
    except (TypeError, ValueError):
        final_time = float("nan")
    if not isinstance(final, dict) or not _close_time(final_time, age):
        return _withheld(common, "WITHHELD_COMMON_CALENDAR_FINAL_CLOCK_MISMATCH", result)
    # Before extinction, reconstruct only from the returned final state. This
    # never selects an accepted prefix or interpolates it to the requested age.
    if "liquid_mass_kg" not in final:
        required = ("released_fraction", "liquid_temperature_K", "time_s", "gas_temperature_K")
        if not all(key in final and math.isfinite(float(final[key])) for key in required):
            return _withheld(common, "WITHHELD_COMMON_CALENDAR_FINAL_STATE_NONFINITE", result)
        state = model.state(float(final["released_fraction"]), [float(final["liquid_temperature_K"]),
                                                                  float(final["time_s"]),
                                                                  float(final["gas_temperature_K"])])
        final = {**final, "liquid_mass_kg": state.liquid_mass_kg,
                 "vapour_nh3_mass_kg": state.vapour_nh3_mass_kg,
                 "primary_vapour_nh3_mass_kg": model.initial_primary_vapour_nh3_mass_kg,
                 "generated_vapour_nh3_mass_kg": model.initial_liquid_mass_kg - state.liquid_mass_kg,
                 "dry_air_mass_kg": model.dry_air_mass_kg}
    ledger = ("liquid_mass_kg", "vapour_nh3_mass_kg", "primary_vapour_nh3_mass_kg",
              "generated_vapour_nh3_mass_kg", "dry_air_mass_kg")
    if not all(key in final and math.isfinite(float(final[key])) and float(final[key]) >= 0.0 for key in ledger):
        return _withheld(common, "WITHHELD_COMMON_CALENDAR_PHASE_LEDGER_NONFINITE", result)
    liquid, vapour, primary = (float(final[key]) for key in ledger[:3])
    mass_residual = primary + model.initial_liquid_mass_kg - liquid - vapour
    phase_h = result.get("total_enthalpy_residual_J")
    if not math.isfinite(mass_residual) or not isinstance(phase_h, (int, float)) or not math.isfinite(float(phase_h)):
        return _withheld(common, "WITHHELD_COMMON_CALENDAR_CONSERVATION_NONFINITE", result)
    if liquid == 0.0:
        tail = result.get("tail")
        try:
            extinction_time = float(tail.get("liquid_extinction_time_s")) if isinstance(tail, dict) else float("nan")
        except (TypeError, ValueError):
            extinction_time = float("nan")
        if (result.get("terminal_reason") != "FINITE_LIQUID_EXTINCTION_THEN_STATIC_GAS_TAIL"
                or not isinstance(tail, dict)
                or not math.isfinite(extinction_time)
                or extinction_time > age + 1e-9 * max(age, 1.0)):
            return _withheld(common, "WITHHELD_COMMON_CALENDAR_STATIC_TAIL_COVERAGE", result)
        phase = "ALL_GAS_STATIC_TAIL"
    else:
        if result.get("terminal_reason") != "REACHED_REQUESTED_TIME":
            return _withheld(common, "WITHHELD_COMMON_CALENDAR_PARTIAL_LIQUID_BRANCH", result)
        phase = "LIQUID_REMAINS_AT_COMMON_CALENDAR"
    return {**common, "status": "UNQUALIFIED_COMMON_CALENDAR_FINITE_CARRIER_ENDPOINT_V2",
            "finite_carrier_status": result.get("status"), "terminal_reason": result.get("terminal_reason"),
            "phase_at_calendar": phase, "final": final, "nh3_phase_mass_residual_kg": mass_residual,
            "phase_reference_enthalpy_residual_J": float(phase_h), "finite_carrier_result": result,
            "scope": "Common-clock finite-carrier endpoint only; no plume/recipient state or transport validation."}
