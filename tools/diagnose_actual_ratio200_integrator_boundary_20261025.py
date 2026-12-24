"""Bounded accepted-state versus trial-stage diagnostic for one actual ratio-200 case.

This tool does not change the candidate closure.  It records whether an
explicit RK stage leaves the liquid property trust domain before the last
accepted state does, then performs a bounded rollback and a positive-domain
temperature reparameterisation with an implicit integrator.  No clip, nudge,
or forced phase conversion is permitted.
"""
from __future__ import annotations

import importlib.util
import json
import math
from pathlib import Path
import sys
import traceback

from scipy.integrate import DOP853, Radau

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "ratio200-integrator-boundary-diagnostic-20261025-r02"
CANDIDATE = ROOT / "candidates" / "nh3_finite_carrier_cohort_20261025"
SOURCE_SCRIPT = ROOT / "tools" / "submit_nurion_actual_primary_finite_carrier_similarity_20261025.py"
sys.path.insert(0, str(CANDIDATE))
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference, SaturatedEntryScopeError


def source_state() -> dict:
    spec = importlib.util.spec_from_file_location("actual_source", SOURCE_SCRIPT)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    states, _ = module.source_states()
    return next(row for row in states if row["source_family"] == "cold" and row["source_pipe_diameter_mm"] == 100 and row["source_bin"] == 0)


def model_for(state: dict) -> SaturatedEntryFiniteCarrierReference:
    scaffold = SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.0, diameter_m=200e-6, dry_air_mass_kg=1e-12, gas_temperature_K=300.0)
    m0 = scaffold.initial_liquid_mass_kg
    primary = state["primary_to_entrained_liquid_mass_ratio"] * m0
    return SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.0, diameter_m=200e-6, dry_air_mass_kg=200.0 * m0, gas_temperature_K=300.0, initial_primary_vapour_nh3_mass_kg=primary, initial_primary_vapour_enthalpy_J=primary * state["primary_vapour_specific_enthalpy_J_kg"])


def safe_state(x: float, y) -> dict:
    return {"released_fraction": float(x), "liquid_temperature_K": float(y[0]), "time_s": float(y[1]), "gas_temperature_K": float(y[2])}


def explicit_accepted_vs_trial(model: SaturatedEntryFiniteCarrierReference, *, rtol: float, max_step: float, target: float) -> dict:
    trials: list[dict] = []
    accepted = [safe_state(0.0, [model.tsat_K, 0.0, model.gas_temperature0_K])]
    def fun(x, y):
        try:
            value = model.rhs(float(x), [float(v) for v in y])
            trials.append({"released_fraction": float(x), "liquid_temperature_K": float(y[0]), "time_s": float(y[1]), "gas_temperature_K": float(y[2]), "outcome": "rhs_ok"})
            return value
        except Exception as exc:
            trials.append({"released_fraction": float(x), "liquid_temperature_K": float(y[0]), "time_s": float(y[1]), "gas_temperature_K": float(y[2]), "outcome": "rhs_exception", "exception": f"{type(exc).__name__}: {exc}"})
            raise
    solver = DOP853(fun, 0.0, [model.tsat_K, 0.0, model.gas_temperature0_K], target, rtol=rtol, atol=(rtol, rtol * 1e-4, rtol), max_step=max_step)
    exception = None
    try:
        while solver.status == "running":
            prior = safe_state(solver.t, solver.y)
            solver.step()
            if solver.t > prior["released_fraction"]:
                accepted.append(safe_state(solver.t, solver.y))
    except Exception as exc:
        exception = f"{type(exc).__name__}: {exc}"
    failure = next((row for row in reversed(trials) if row["outcome"] == "rhs_exception"), None)
    return {"method": "DOP853", "rtol": rtol, "max_fraction_step": max_step, "target_released_fraction": target, "solver_status": solver.status, "exception": exception, "last_accepted": accepted[-1], "accepted_steps": len(accepted) - 1, "failing_trial": failure, "last_trial_records": trials[-40:], "minimum_accepted_liquid_temperature_K": min(row["liquid_temperature_K"] for row in accepted)}


def bounded_rollback(model: SaturatedEntryFiniteCarrierReference, *, rtol: float, target: float) -> dict:
    # Work budget: five reductions, 5e-8 smallest x step, no retry at the same cap.
    caps = (5e-4, 1e-4, 2e-5, 4e-6, 8e-7, 5e-8)
    origin_x = 0.0; origin_y = [model.tsat_K, 0.0, model.gas_temperature0_K]; attempts = []
    for cap in caps:
        trace = explicit_accepted_vs_trial_from(model, rtol=rtol, max_step=cap, target=target, origin_x=origin_x, origin_y=origin_y)
        attempts.append(trace)
        if trace["exception"] is None:
            return {"status": "REACHED_TARGET", "work_budget": {"caps": caps, "used": len(attempts)}, "attempts": attempts}
        state = trace["last_accepted"]
        if state["released_fraction"] <= origin_x + 1e-15:
            continue
        origin_x = state["released_fraction"]; origin_y = [state["liquid_temperature_K"], state["time_s"], state["gas_temperature_K"]]
    return {"status": "WITHHELD_AFTER_DECLARED_MIN_STEP", "work_budget": {"caps": caps, "used": len(attempts)}, "last_accepted": attempts[-1]["last_accepted"], "last_failing_trial": attempts[-1]["failing_trial"], "attempts": attempts}


def explicit_accepted_vs_trial_from(model, *, rtol, max_step, target, origin_x, origin_y) -> dict:
    trials=[]; accepted=[safe_state(origin_x, origin_y)]
    def fun(x,y):
        try:
            value=model.rhs(float(x),[float(v) for v in y]); trials.append({"released_fraction":float(x),"liquid_temperature_K":float(y[0]),"time_s":float(y[1]),"gas_temperature_K":float(y[2]),"outcome":"rhs_ok"}); return value
        except Exception as exc:
            trials.append({"released_fraction":float(x),"liquid_temperature_K":float(y[0]),"time_s":float(y[1]),"gas_temperature_K":float(y[2]),"outcome":"rhs_exception","exception":f"{type(exc).__name__}: {exc}"}); raise
    solver=DOP853(fun,origin_x,origin_y,target,rtol=rtol,atol=(rtol,rtol*1e-4,rtol),max_step=max_step); exception=None
    try:
        while solver.status=='running':
            prior=solver.t; solver.step()
            if solver.t>prior: accepted.append(safe_state(solver.t,solver.y))
    except Exception as exc: exception=f"{type(exc).__name__}: {exc}"
    return {"method":"DOP853_rollback","rtol":rtol,"max_fraction_step":max_step,"origin":safe_state(origin_x,origin_y),"solver_status":solver.status,"exception":exception,"last_accepted":accepted[-1],"accepted_steps":len(accepted)-1,"failing_trial":next((r for r in reversed(trials) if r['outcome']=='rhs_exception'),None),"last_trial_records":trials[-40:],"minimum_accepted_liquid_temperature_K":min(r['liquid_temperature_K'] for r in accepted)}


def transformed_implicit(model: SaturatedEntryFiniteCarrierReference, *, rtol: float, max_step: float, target: float) -> dict:
    # T_liquid=T_triple+exp(z) is a variable transformation, not temperature
    # clipping. Every stage evaluated by the closure therefore remains strictly
    # inside the liquid-property domain.
    trials=[]; gap0=model.tsat_K-model.triple_temperature_K
    def fun(x,z):
        liquid_temperature=model.triple_temperature_K+math.exp(float(z[0]))
        y=[liquid_temperature,float(z[1]),float(z[2])]
        try:
            dy=model.rhs(float(x),y); trials.append({"released_fraction":float(x),"liquid_temperature_K":liquid_temperature,"time_s":float(z[1]),"gas_temperature_K":float(z[2]),"outcome":"rhs_ok"})
            return [dy[0]/(liquid_temperature-model.triple_temperature_K),dy[1],dy[2]]
        except Exception as exc:
            trials.append({"released_fraction":float(x),"liquid_temperature_K":liquid_temperature,"time_s":float(z[1]),"gas_temperature_K":float(z[2]),"outcome":"rhs_exception","exception":f"{type(exc).__name__}: {exc}"}); raise
    solver=Radau(fun,0.0,[math.log(gap0),0.0,model.gas_temperature0_K],target,rtol=rtol,atol=(rtol,rtol*1e-4,rtol),max_step=max_step); accepted=[safe_state(0.0,[model.tsat_K,0.0,model.gas_temperature0_K])]; exception=None
    try:
        while solver.status=='running':
            prior=solver.t;solver.step()
            if solver.t>prior:
                y=[model.triple_temperature_K+math.exp(float(solver.y[0])),float(solver.y[1]),float(solver.y[2])];accepted.append(safe_state(solver.t,y))
    except Exception as exc: exception=f"{type(exc).__name__}: {exc}"
    return {"method":"Radau_log_liquid_temperature_trust_domain","rtol":rtol,"max_fraction_step":max_step,"target_released_fraction":target,"solver_status":solver.status,"exception":exception,"last_accepted":accepted[-1],"accepted_steps":len(accepted)-1,"failing_trial":next((r for r in reversed(trials) if r['outcome']=='rhs_exception'),None),"last_trial_records":trials[-40:],"minimum_accepted_liquid_temperature_K":min(r['liquid_temperature_K'] for r in accepted),"minimum_accepted_liquid_temperature_margin_to_triple_K":min(r['liquid_temperature_K']-model.triple_temperature_K for r in accepted)}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=False)
    state=source_state(); model=model_for(state); target=1.0-1e-6
    implicit=transformed_implicit(model,rtol=2.5e-9,max_step=5e-4,target=target)
    implicit_tail=None
    if implicit["exception"] is None and implicit["last_accepted"]["released_fraction"] >= target-1e-12:
        state_at_tail=implicit["last_accepted"]
        try:
            implicit_tail=model._finite_extinction_tail(target,[state_at_tail["liquid_temperature_K"],state_at_tail["time_s"],state_at_tail["gas_temperature_K"]])
        except Exception as exc:
            implicit_tail={"exception":f"{type(exc).__name__}: {exc}"}
    result={"status":"DIAGNOSTIC_ONLY_NOT_PHYSICALLY_VALIDATED","source_state":state,"condition":{"air_to_initial_liquid_mass_ratio":200.0,"diameter_m":200e-6,"nominal_transfer_multipliers":True,"target_released_fraction":target},"he_phase_branch":model.homogeneous_equilibrium_phase_branch(),"candidate_triple_temperature_K":model.triple_temperature_K,"candidate_saturation_temperature_K":model.tsat_K,"explicit_baseline":explicit_accepted_vs_trial(model,rtol=2.5e-9,max_step=5e-4,target=target),"bounded_rollback":bounded_rollback(model,rtol=2.5e-9,target=target),"transformed_implicit":implicit,"transformed_implicit_tail":implicit_tail,"rules":{"temperature_clip_or_nudge":False,"physical_boundary_claim":False,"work_budget":"six max-step caps, no repeated cap"}}
    (OUT/"audit.json").write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({"output":str(OUT),"explicit_exception":result['explicit_baseline']['exception'],"rollback_status":result['bounded_rollback']['status'],"implicit_exception":result['transformed_implicit']['exception']},indent=2))


if __name__=="__main__": main()
