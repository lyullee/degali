"""Frozen v2 independent Radau/log-temperature numerical control.

The v1 control retained a raw ``math.exp(z)`` stage and therefore reported a
generic math-domain failure when an unaccepted implicit stage left floating
point range.  This v2 control records that trial and locally rolls the Radau
step back from the prior accepted state.  It does not clip ``z`` or
temperature, nudge the saturated entry, or alter the physical closure.
"""
from __future__ import annotations

import math
import sys

from scipy.integrate import Radau

from bounded_trust_domain_integrator import BoundedIntegrationScopeError, _accepted_domain, _record
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference


def run_bounded_radau_log_temperature_control(model: SaturatedEntryFiniteCarrierReference, *, target_released_fraction: float, rtol: float = 2.5e-9, initial_max_fraction_step: float = 5e-4, minimum_max_fraction_step: float = 5e-9, retry_limit: int = 8, rhs_evaluation_budget: int = 300000) -> dict:
    if not 0.0 < target_released_fraction < 1.0 or not all(math.isfinite(v) and v > 0.0 for v in (rtol, initial_max_fraction_step, minimum_max_fraction_step)) or minimum_max_fraction_step > initial_max_fraction_step:
        raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_RADAU_CONTROL_RANGE")
    # At a smaller gap, adding the value to T_triple would round exactly back
    # to T_triple.  Treat it as an invalid *trial-coordinate* state, never as
    # a liquid physical boundary; the accepted state is retained for rollback.
    coordinate_lower = math.log(math.ulp(model.triple_temperature_K))
    coordinate_upper = math.log(sys.float_info.max) - 2.0
    x = 0.0; z = [math.log(model.tsat_K - model.triple_temperature_K), 0.0, model.gas_temperature0_K]
    accepted = [_record(x, [model.tsat_K, 0.0, model.gas_temperature0_K])]; attempts=[]; trials=[]; rhs_count=0; rollback_total=0; retry_streak=0; cap=initial_max_fraction_step; solver=None
    def fun(stage_x, stage_z):
        nonlocal rhs_count
        rhs_count += 1
        if rhs_count > rhs_evaluation_budget: raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_RADAU_RHS_BUDGET")
        coordinate=float(stage_z[0])
        if not coordinate_lower < coordinate < coordinate_upper:
            trials.append({"released_fraction":float(stage_x),"log_liquid_temperature_gap":coordinate,"outcome":"rhs_exception","exception":"WITHHELD_RADAU_LOG_TRIAL_COORDINATE_RANGE"})
            raise BoundedIntegrationScopeError("WITHHELD_RADAU_LOG_TRIAL_COORDINATE_RANGE")
        liquid_temperature=model.triple_temperature_K+math.exp(coordinate); values=[liquid_temperature,float(stage_z[1]),float(stage_z[2])]
        try:
            rhs=model.rhs(float(stage_x),values);trials.append({**_record(stage_x,values),"log_liquid_temperature_gap":coordinate,"outcome":"rhs_ok"});return [rhs[0]/(liquid_temperature-model.triple_temperature_K),rhs[1],rhs[2]]
        except Exception as exc:
            trials.append({**_record(stage_x,values),"log_liquid_temperature_gap":coordinate,"outcome":"rhs_exception","exception":f"{type(exc).__name__}: {exc}"});raise
    while x < target_released_fraction-1e-13:
        start_x,start_z=x,list(z);trial_start=len(trials)
        if solver is None: solver=Radau(fun,start_x,start_z,target_released_fraction,rtol=rtol,atol=(rtol,rtol*1e-4,rtol),max_step=cap)
        try:
            solver.step()
            if solver.t <= start_x: raise BoundedIntegrationScopeError("WITHHELD_BOUNDED_RADAU_NO_ACCEPTED_PROGRESS")
            coordinate=float(solver.y[0])
            if not coordinate_lower < coordinate < coordinate_upper: raise BoundedIntegrationScopeError("WITHHELD_RADAU_LOG_ACCEPTED_COORDINATE_RANGE")
            values=[model.triple_temperature_K+math.exp(coordinate),float(solver.y[1]),float(solver.y[2])];_accepted_domain(model,float(solver.t),values)
            attempts.append({"start":accepted[-1],"accepted":_record(solver.t,values),"max_fraction_step":cap,"rhs_evaluations":len(trials)-trial_start})
            x=float(solver.t);z=[coordinate,float(solver.y[1]),float(solver.y[2])];accepted.append(_record(x,values));retry_streak=0
        except Exception as exc:
            attempts.append({"start":accepted[-1],"accepted":None,"max_fraction_step":cap,"rhs_evaluations":len(trials)-trial_start,"trial_exception":f"{type(exc).__name__}: {exc}","failing_trial":trials[-1] if len(trials)>trial_start else None})
            retry_streak+=1;rollback_total+=1
            if retry_streak>retry_limit or cap<=minimum_max_fraction_step:
                return {"status":"WITHHELD_BOUNDED_RADAU_LOG_CONTROL","exception":"WITHHELD_BOUNDED_RADAU_ROLLBACK_LIMIT","final":accepted[-1],"accepted_states":accepted,"attempt_log":attempts,"last_trial_records":trials[-80:],"total_rhs_evaluations":rhs_count,"rollback_total":rollback_total,"controls":{"initial_max_fraction_step":initial_max_fraction_step,"minimum_max_fraction_step":minimum_max_fraction_step,"retry_limit":retry_limit,"rhs_evaluation_budget":rhs_evaluation_budget},"temperature_nudge_applied":False,"temperature_clip_applied":False,"physical_validation":False}
            cap=max(minimum_max_fraction_step,cap/5.0);solver=None
    return {"status":"COMPLETED_BOUNDED_RADAU_LOG_TEMPERATURE_CONTROL_NOT_PHYSICALLY_VALIDATED","exception":None,"target_released_fraction":target_released_fraction,"final":accepted[-1],"accepted_states":accepted,"attempt_log":attempts,"last_trial_records":trials[-80:],"total_rhs_evaluations":rhs_count,"rollback_total":rollback_total,"controls":{"initial_max_fraction_step":initial_max_fraction_step,"minimum_max_fraction_step":minimum_max_fraction_step,"retry_limit":retry_limit,"rhs_evaluation_budget":rhs_evaluation_budget},"temperature_nudge_applied":False,"temperature_clip_applied":False,"physical_validation":False}
