"""Bounded DOP853 trust-domain runner for the saturated-entry reference.

This is an integration-candidate wrapper, not a new transfer or phase model.
It preserves every constitutive call in ``saturated_entry_finite_carrier_reference``.
If a trial stage is outside the declared property domain, it rolls back to the
last accepted state and reduces the local fraction-step cap.  It never clips
temperature, nudges an endpoint, converts liquid to vapour, or restarts from
``x=0``.  Exhausting a declared retry/min-step/RHS budget is withheld.
"""
from __future__ import annotations

import math
from typing import Callable

from scipy.integrate import DOP853, Radau

from saturated_entry_finite_carrier_reference import M_AIR, M_NH3, SaturatedEntryFiniteCarrierReference, SaturatedEntryScopeError


class BoundedIntegrationScopeError(SaturatedEntryScopeError):
    pass


def _record(x: float, values) -> dict:
    return {"released_fraction": float(x), "liquid_temperature_K": float(values[0]), "time_s": float(values[1]), "gas_temperature_K": float(values[2])}


def _surface_margin(model: SaturatedEntryFiniteCarrierReference, x: float, liquid_temperature_K: float) -> float:
    props = model.liquid_interface(liquid_temperature_K)
    y = props["psat"] / model.pressure_Pa
    y_surface = y * M_NH3 / (y * M_NH3 + (1.0 - y) * M_AIR)
    return y_surface - model.bulk_mass_fraction(x)


def _accepted_domain(model: SaturatedEntryFiniteCarrierReference, x: float, values, *, include_surface: bool = True) -> None:
    # These are exactly the existing closure guards, evaluated only on accepted
    # states or a requested dense-output event root.
    model.liquid_interface(float(values[0]))
    model._require_bulk_gas_undersaturated(float(x), float(values[2]))
    if include_surface and _surface_margin(model, float(x), float(values[0])) < 0.0:
        raise BoundedIntegrationScopeError("WITHHELD_BULK_SATURATION_OR_CONDENSATION_ACCEPTED_STATE")


def _valid_dense_root(model, dense: Callable[[float], object], x: float) -> list[float]:
    values = [float(v) for v in dense(x)]
    # Surface saturation itself is the root being located; it is allowed here.
    # The liquid and bulk-gas property domains must still hold at every probe.
    _accepted_domain(model, x, values, include_surface=False)
    return values


def _dense_root(model, dense, low: float, high: float, value: Callable[[float, list[float]], float], *, direction: int) -> tuple[float, list[float]]:
    """Bisection only while dense states remain inside the declared domain."""
    low_values = _valid_dense_root(model, dense, low); high_values = _valid_dense_root(model, dense, high)
    f_low = value(low, low_values); f_high = value(high, high_values)
    if direction > 0 and not (f_low <= 0.0 <= f_high): raise BoundedIntegrationScopeError("WITHHELD_DENSE_EVENT_BRACKET")
    if direction < 0 and not (f_low >= 0.0 >= f_high): raise BoundedIntegrationScopeError("WITHHELD_DENSE_EVENT_BRACKET")
    for _ in range(80):
        mid = (low + high) / 2.0; mid_values = _valid_dense_root(model, dense, mid); f_mid = value(mid, mid_values)
        if abs(high - low) <= 2e-13: return mid, mid_values
        if (direction > 0 and f_mid >= 0.0) or (direction < 0 and f_mid <= 0.0): high, high_values, f_high = mid, mid_values, f_mid
        else: low, low_values, f_low = mid, mid_values, f_mid
    return (low + high) / 2.0, _valid_dense_root(model, dense, (low + high) / 2.0)


def run_bounded_dop853(model: SaturatedEntryFiniteCarrierReference, *, until_s: float, rtol: float = 2.5e-9, initial_max_fraction_step: float = 5e-4, minimum_max_fraction_step: float = 5e-8, retry_limit: int = 6, rhs_evaluation_budget: int = 250000, tail_liquid_fraction: float = 1e-8) -> dict:
    """Run the unchanged model with local accepted-state rollback.

    ``initial_max_fraction_step`` is a cap, not a promise about each accepted
    RK step. Every caught trial exception is retained with its stage state.
    A physical boundary is only reported from an accepted state or a valid,
    in-domain dense-output root; trial exceptions alone are numerical-domain
    evidence, never a physical-boundary conclusion.
    """
    controls = (until_s, rtol, initial_max_fraction_step, minimum_max_fraction_step, tail_liquid_fraction)
    if not all(math.isfinite(v) and v > 0.0 for v in controls) or not 0.0 < tail_liquid_fraction < 1.0 or retry_limit < 0 or rhs_evaluation_budget < 1:
        raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_INTEGRATOR_CONTROL_RANGE")
    if minimum_max_fraction_step > initial_max_fraction_step:
        raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_INTEGRATOR_STEP_RANGE")
    tail_start = 1.0 - tail_liquid_fraction
    x = 0.0; values = [model.tsat_K, 0.0, model.gas_temperature0_K]
    initial = _record(x, values); accepted = [initial]; attempt_log: list[dict] = []; trial_log: list[dict] = []; rhs_count = 0; retry_streak = 0; rollback_total = 0; cap = initial_max_fraction_step
    terminal = None; terminal_values = None; solver = None
    def fun(stage_x, stage_values):
        nonlocal rhs_count
        rhs_count += 1
        if rhs_count > rhs_evaluation_budget: raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_INTEGRATOR_RHS_BUDGET")
        try:
            answer = model.rhs(float(stage_x), [float(v) for v in stage_values])
            trial_log.append({**_record(stage_x, stage_values), "outcome": "rhs_ok"}); return answer
        except Exception as exc:
            trial_log.append({**_record(stage_x, stage_values), "outcome": "rhs_exception", "exception": f"{type(exc).__name__}: {exc}"}); raise
    while x < tail_start - 1e-13:
        start_x, start_values = x, list(values); caught = None; trial_start = len(trial_log)
        # Keep the adaptive DOP853 instance across accepted steps.  A new
        # instance is made only after an invalid *unaccepted* trial, starting
        # from the recorded prior accepted x/y with the reduced local cap.
        if solver is None:
            solver = DOP853(fun, start_x, start_values, tail_start, rtol=rtol, atol=(rtol, rtol * 1e-4, rtol), max_step=cap)
        try:
            solver.step()
            if solver.t <= start_x: raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_INTEGRATOR_NO_ACCEPTED_PROGRESS")
            candidate_x, candidate_values = float(solver.t), [float(v) for v in solver.y]
            _accepted_domain(model, candidate_x, candidate_values, include_surface=False)
            dense = solver.dense_output()
            if start_values[1] < until_s <= candidate_values[1]:
                root_x, root_values = _dense_root(model, dense, start_x, candidate_x, lambda _x, y: y[1] - until_s, direction=1)
                terminal, terminal_values = "REACHED_REQUESTED_TIME", [root_x, *root_values]
                attempt_log.append({"start": _record(start_x, start_values), "accepted": _record(candidate_x, candidate_values), "max_fraction_step": cap, "rhs_evaluations": len(trial_log)-trial_start, "event_root": _record(root_x, root_values)})
                x, values = root_x, root_values; accepted.append(_record(x, values)); break
            surface_start, surface_end = _surface_margin(model, start_x, start_values[0]), _surface_margin(model, candidate_x, candidate_values[0])
            if surface_start > 0.0 >= surface_end:
                root_x, root_values = _dense_root(model, dense, start_x, candidate_x, lambda q, y: _surface_margin(model, q, y[0]), direction=-1)
                terminal, terminal_values = "WITHHELD_BULK_SATURATION_OR_CONDENSATION_ACCEPTED_ROOT", [root_x, *root_values]
                attempt_log.append({"start": _record(start_x, start_values), "accepted": _record(candidate_x, candidate_values), "max_fraction_step": cap, "rhs_evaluations": len(trial_log)-trial_start, "event_root": _record(root_x, root_values)})
                x, values = root_x, root_values; accepted.append(_record(x, values)); break
            attempt_log.append({"start": _record(start_x, start_values), "accepted": _record(candidate_x, candidate_values), "max_fraction_step": cap, "rhs_evaluations": len(trial_log)-trial_start})
            x, values = candidate_x, candidate_values; accepted.append(_record(x, values)); retry_streak = 0
        except Exception as exc:
            caught = f"{type(exc).__name__}: {exc}"
            attempt_log.append({"start": _record(start_x, start_values), "accepted": None, "max_fraction_step": cap, "rhs_evaluations": len(trial_log)-trial_start, "trial_exception": caught, "failing_trial": trial_log[-1] if len(trial_log)>trial_start else None})
            # Only this local unaccepted step is discarded. The preceding
            # accepted x/y remains the next initial condition.
            retry_streak += 1; rollback_total += 1; next_cap = max(minimum_max_fraction_step, cap / 5.0)
            if retry_streak > retry_limit or cap <= minimum_max_fraction_step:
                return {"status": "WITHHELD_BOUNDED_TRIAL_DOMAIN_OR_NUMERICAL_LIMIT", "terminal_reason": "WITHHELD_BOUNDED_ROLLBACK_LIMIT", "initial": initial, "final": _record(x, values), "accepted_states": accepted, "attempt_log": attempt_log, "last_trial_records": trial_log[-80:], "total_rhs_evaluations": rhs_count, "rollback_total": rollback_total, "retry_streak": retry_streak, "controls": {"initial_max_fraction_step": initial_max_fraction_step, "minimum_max_fraction_step": minimum_max_fraction_step, "retry_limit": retry_limit, "rhs_evaluation_budget": rhs_evaluation_budget}, "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}
            cap = next_cap; solver = None
    if terminal == "REACHED_REQUESTED_TIME":
        final = _record(x, values); state = model.state(x, values); total = state.liquid_mass_kg * model.liquid_interface(state.liquid_temperature_K)["h_l"] + model.gas_enthalpy_J(state.vapour_nh3_mass_kg, state.gas_temperature_K)
        residual = model.initial_total_enthalpy_J - total; scale = max(abs(model.initial_total_enthalpy_J), abs(total), 1.0)
        return {"status": "COMPLETED_BOUNDED_SATURATED_ENTRY_SCREEN_NOT_PHYSICALLY_VALIDATED", "terminal_reason": terminal, "initial": initial, "final": final, "total_enthalpy_residual_J": residual, "total_enthalpy_residual_normalized": residual / scale, "accepted_states": accepted, "attempt_log": attempt_log, "last_trial_records": trial_log[-80:], "total_rhs_evaluations": rhs_count, "rollback_total": rollback_total, "retry_streak": retry_streak, "controls": {"initial_max_fraction_step": initial_max_fraction_step, "minimum_max_fraction_step": minimum_max_fraction_step, "retry_limit": retry_limit, "rhs_evaluation_budget": rhs_evaluation_budget}, "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}
    if terminal:
        return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "terminal_reason": terminal, "initial": initial, "final": _record(x, values), "accepted_states": accepted, "attempt_log": attempt_log, "last_trial_records": trial_log[-80:], "total_rhs_evaluations": rhs_count, "rollback_total": rollback_total, "retry_streak": retry_streak, "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}
    try:
        tail = model._finite_extinction_tail(x, values)
    except SaturatedEntryScopeError as exc:
        return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "terminal_reason": str(exc), "initial": initial, "final": _record(x, values), "accepted_states": accepted, "attempt_log": attempt_log, "last_trial_records": trial_log[-80:], "total_rhs_evaluations": rhs_count, "rollback_total": rollback_total, "retry_streak": retry_streak, "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}
    if tail["liquid_extinction_time_s"] > until_s:
        return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "terminal_reason": "WITHHELD_TAIL_CROSSES_REQUESTED_HORIZON", "initial": initial, "tail": tail, "accepted_states": accepted, "attempt_log": attempt_log, "last_trial_records": trial_log[-80:], "total_rhs_evaluations": rhs_count, "rollback_total": rollback_total, "retry_streak": retry_streak, "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}
    final = {"released_fraction": 1.0, "time_s": until_s, "liquid_temperature_K": None, "gas_temperature_K": tail["all_gas_temperature_K"], "liquid_mass_kg": 0.0, "vapour_nh3_mass_kg": tail["final_vapour_nh3_mass_kg"], "generated_vapour_nh3_mass_kg": model.initial_liquid_mass_kg, "primary_vapour_nh3_mass_kg": model.initial_primary_vapour_nh3_mass_kg, "dry_air_mass_kg": model.dry_air_mass_kg}
    scale = max(abs(model.initial_total_enthalpy_J), abs(model.gas_enthalpy_J(final["vapour_nh3_mass_kg"], final["gas_temperature_K"])), 1.0)
    return {"status": "COMPLETED_BOUNDED_FINITE_LIQUID_EXTINCTION_STATIC_GAS_TAIL_NOT_PHYSICALLY_VALIDATED", "terminal_reason": "FINITE_LIQUID_EXTINCTION_THEN_STATIC_GAS_TAIL", "initial": initial, "final": final, "tail": tail, "total_enthalpy_residual_J": tail["total_enthalpy_residual_J"], "total_enthalpy_residual_normalized": tail["total_enthalpy_residual_J"] / scale, "accepted_states": accepted, "attempt_log": attempt_log, "last_trial_records": trial_log[-80:], "total_rhs_evaluations": rhs_count, "rollback_total": rollback_total, "retry_streak": retry_streak, "controls": {"initial_max_fraction_step": initial_max_fraction_step, "minimum_max_fraction_step": minimum_max_fraction_step, "retry_limit": retry_limit, "rhs_evaluation_budget": rhs_evaluation_budget}, "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}


def run_radau_log_temperature_control(model: SaturatedEntryFiniteCarrierReference, *, target_released_fraction: float, rtol: float = 2.5e-9, max_fraction_step: float = 5e-4) -> dict:
    """Independent log(Tl-Ttriple) integration control; it is not production output."""
    if not 0.0 < target_released_fraction < 1.0: raise BoundedIntegrationScopeError("WITHHELD_RADAU_CONTROL_RANGE")
    gap = model.tsat_K - model.triple_temperature_K; trials = []
    def fun(x, z):
        liquid_temperature = model.triple_temperature_K + math.exp(float(z[0])); values = [liquid_temperature, float(z[1]), float(z[2])]
        try:
            rhs = model.rhs(float(x), values); trials.append({**_record(x, values), "outcome": "rhs_ok"})
            return [rhs[0] / (liquid_temperature - model.triple_temperature_K), rhs[1], rhs[2]]
        except Exception as exc:
            trials.append({**_record(x, values), "outcome": "rhs_exception", "exception": f"{type(exc).__name__}: {exc}"}); raise
    solver = Radau(fun, 0.0, [math.log(gap), 0.0, model.gas_temperature0_K], target_released_fraction, rtol=rtol, atol=(rtol, rtol * 1e-4, rtol), max_step=max_fraction_step); accepted = [_record(0.0, [model.tsat_K, 0.0, model.gas_temperature0_K])]; exception = None
    try:
        while solver.status == "running":
            prior = solver.t; solver.step()
            if solver.t > prior:
                values = [model.triple_temperature_K + math.exp(float(solver.y[0])), float(solver.y[1]), float(solver.y[2])]; _accepted_domain(model, solver.t, values); accepted.append(_record(solver.t, values))
    except Exception as exc: exception = f"{type(exc).__name__}: {exc}"
    return {"status": "COMPLETED_RADAU_LOG_TEMPERATURE_CONTROL_NOT_PHYSICALLY_VALIDATED" if exception is None else "WITHHELD_RADAU_LOG_TEMPERATURE_CONTROL", "exception": exception, "target_released_fraction": target_released_fraction, "final": accepted[-1], "accepted_states": accepted, "accepted_steps": len(accepted) - 1, "last_trial_records": trials[-80:], "temperature_nudge_applied": False, "temperature_clip_applied": False, "physical_validation": False}
