"""Evaluate a finite-carrier cohort at one absolute calendar time.

This is an accounting/finite-carrier endpoint wrapper. It deliberately has no
plume position, receiver, interpolation, gas-forcing, or all-gas conversion.
The requested model integrator owns the phase state at the exact cohort age.
"""
from __future__ import annotations

import math
from typing import Callable

from bounded_trust_domain_integrator import run_bounded_dop853


def common_calendar_age_s(*, generation_start_time_s: float, generation_end_time_s: float,
                          calendar_time_s: float = 600.0) -> float:
    values = (generation_start_time_s, generation_end_time_s, calendar_time_s)
    if not all(math.isfinite(v) for v in values) or generation_start_time_s < 0.0 or generation_end_time_s <= generation_start_time_s:
        raise ValueError("finite nonnegative increasing source interval required")
    return calendar_time_s - (generation_start_time_s + generation_end_time_s) / 2.0


def evaluate_common_calendar_endpoint(*, model, generation_start_time_s: float,
                                      generation_end_time_s: float, calendar_time_s: float = 600.0,
                                      runner: Callable | None = None, **runner_controls) -> dict:
    """Return the actual finite-carrier state at ``calendar_time_s`` or withhold.

    A bin which has not yet been generated is never back-propagated. A liquid
    state stays liquid if the requested age ends before extinction. The bounded
    runner may return its declared static all-gas tail only after it independently
    reaches finite extinction; this wrapper neither creates nor extends it.
    """
    age = common_calendar_age_s(generation_start_time_s=generation_start_time_s,
                                generation_end_time_s=generation_end_time_s,
                                calendar_time_s=calendar_time_s)
    common = {"calendar_time_s": calendar_time_s,
              "generation_start_time_s": generation_start_time_s,
              "generation_end_time_s": generation_end_time_s,
              "generation_midpoint_time_s": (generation_start_time_s + generation_end_time_s) / 2.0,
              "cohort_age_s": age, "interpolation_applied": False,
              "forced_all_gas_applied": False, "accepted_history_state_substitution_applied": False,
              "recipient_qualified": False, "physical_validation": False}
    if age < 0.0:
        return {**common, "status": "WITHHELD_COMMON_CALENDAR_BEFORE_SOURCE_GENERATION",
                "scope": "No backward evolution or source-time reset."}
    result = (runner or run_bounded_dop853)(model, until_s=age, **runner_controls)
    final = result.get("final")
    if final is None:
        return {**common, "status": "WITHHELD_COMMON_CALENDAR_FINITE_CARRIER_SCOPE",
                "finite_carrier_status": result.get("status"), "terminal_reason": result.get("terminal_reason"),
                "finite_carrier_result": result, "scope": "No phase state emitted outside the finite-carrier scope."}
    # The bounded runner records only (x, Tl, t, Tg) before extinction; obtain
    # phase inventories from the same model state, never by interpolating its
    # accepted history or assigning an all-gas endpoint.
    if "liquid_mass_kg" not in final:
        state = model.state(float(final["released_fraction"]), [float(final["liquid_temperature_K"]),
                                                                  float(final["time_s"]),
                                                                  float(final["gas_temperature_K"])])
        final = {**final, "liquid_mass_kg": state.liquid_mass_kg,
                 "vapour_nh3_mass_kg": state.vapour_nh3_mass_kg,
                 "primary_vapour_nh3_mass_kg": model.initial_primary_vapour_nh3_mass_kg,
                 "generated_vapour_nh3_mass_kg": model.initial_liquid_mass_kg - state.liquid_mass_kg,
                 "dry_air_mass_kg": model.dry_air_mass_kg}
    liquid = float(final["liquid_mass_kg"]); vapour = float(final["vapour_nh3_mass_kg"])
    primary = float(final["primary_vapour_nh3_mass_kg"]); generated = float(final["generated_vapour_nh3_mass_kg"])
    # ``generated`` is the evaporated subset of the initial liquid, whereas
    # vapour already includes primary plus generated mass. The conserved NH3
    # total is therefore primary plus *initial* liquid, not primary+generated.
    mass_residual = primary + model.initial_liquid_mass_kg - liquid - vapour
    phase = "ALL_GAS_STATIC_TAIL" if liquid == 0.0 else "LIQUID_REMAINS_AT_COMMON_CALENDAR"
    return {**common, "status": "UNQUALIFIED_COMMON_CALENDAR_FINITE_CARRIER_ENDPOINT",
            "finite_carrier_status": result.get("status"), "terminal_reason": result.get("terminal_reason"),
            "phase_at_calendar": phase, "final": final,
            "nh3_phase_mass_residual_kg": mass_residual,
            "phase_reference_enthalpy_residual_J": result.get("total_enthalpy_residual_J"),
            "finite_carrier_result": result,
            "scope": "Common-clock finite-carrier endpoint only; no plume/recipient state or transport validation."}
