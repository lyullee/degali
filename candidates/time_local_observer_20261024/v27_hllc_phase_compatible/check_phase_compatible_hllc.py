"""Audits for v27; any invalid state remains a recorded failure, not a repair."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from phase_compatible_hllc import Contract, Material, advance_periodic, primitive, state_from_common_pressure

ROOT = Path(__file__).resolve().parent
P0 = 101325.0
CONTRACT = Contract(
    materials=(Material("air_verification", 287.0, 718.0, 1000.0), Material("nh3_verification", 488.0, 1693.0, -2000.0)),
    reference_temperature_k=300.0,
    reference_id="ideal_gas_contact_diagnostic_only",
)


def speed(field):
    return max(abs(primitive(q, CONTRACT)["velocity"]) + primitive(q, CONTRACT)["sound_speed"] for q in field)


def evolve(field, final_time_s, cfl=0.20):
    q = np.asarray(field, float).copy(); dx = 1.0 / len(q); initial = q[:, 1:].sum(axis=0); time = 0.0; steps = 0; cfl_max = 0.0
    while time < final_time_s - 1e-16:
        dt = min(cfl * dx / speed(q), final_time_s - time)
        result = advance_periodic(q, dx_m=dx, dt_s=dt, contract=CONTRACT)
        q = result["field"]; time += dt; steps += 1; cfl_max = max(cfl_max, result["CFL"])
    residual = np.abs(q[:, 1:].sum(axis=0) - initial) / np.maximum(np.abs(initial), 1.0)
    return q, {"steps": steps, "cfl_max": cfl_max, "conservation_relative": residual.tolist()}


def contact(n, temperature, velocity):
    left = state_from_common_pressure(alpha=1.0, pressure_pa=P0, temperatures_k=(300.0, temperature), velocity_m_s=velocity, contract=CONTRACT)
    right = state_from_common_pressure(alpha=0.0, pressure_pa=P0, temperatures_k=(300.0, temperature), velocity_m_s=velocity, contract=CONTRACT)
    try:
        q, audit = evolve(np.vstack([left if i < n // 2 else right for i in range(n)]), 2e-4)
        p = np.array([primitive(cell, CONTRACT)["pressure"] for cell in q]); alpha = q[:, 0]
        defect = float(np.max(np.abs(p - P0)) / P0)
        compat = all(primitive(cell, CONTRACT) for cell in q)
        passed = defect <= 1e-10 and max(audit["conservation_relative"]) <= 1e-12 and alpha.min() >= -1e-12 and alpha.max() <= 1.0 + 1e-12 and compat
        return {"N":n,"right_temperature_k":temperature,"velocity_m_s":velocity,"status":"FINITE","pressure_relative_defect":defect,"alpha_range":[float(alpha.min()),float(alpha.max())],"passed":bool(passed),**audit}
    except Exception as error:
        return {"N":n,"right_temperature_k":temperature,"velocity_m_s":velocity,"status":"WITHHELD_"+type(error).__name__,"detail":str(error),"passed":False}


def acoustic(n, alpha, temperatures):
    x = (np.arange(n) + .5) / n; initial_pressure = P0 + 500.0 * np.sin(2*np.pi*x)
    start = np.vstack([state_from_common_pressure(alpha=alpha, pressure_pa=float(p), temperatures_k=temperatures, velocity_m_s=0.0, contract=CONTRACT) for p in initial_pressure])
    initial_alpha = start[:,0].copy()
    try:
        q, audit = evolve(start, 1e-4); deviation = float(np.max(np.abs(q[:,0]-initial_alpha))); pressure = np.array([primitive(cell, CONTRACT)["pressure"] for cell in q])
        return {"N":n,"alpha_initial":alpha,"status":"FINITE","alpha_deviation_max":deviation,"pressure_range_pa":[float(pressure.min()),float(pressure.max())],"passed_pure_alpha_invariance":bool(alpha in (0.0,1.0) and deviation <= 1e-12),**audit}
    except Exception as error:
        return {"N":n,"alpha_initial":alpha,"status":"WITHHELD_"+type(error).__name__,"detail":str(error),"passed_pure_alpha_invariance":False}


def pressure_jump(n):
    left = state_from_common_pressure(alpha=.5,pressure_pa=P0+1000.,temperatures_k=(300.,280.),velocity_m_s=0.,contract=CONTRACT)
    right = state_from_common_pressure(alpha=.5,pressure_pa=P0-1000.,temperatures_k=(300.,280.),velocity_m_s=0.,contract=CONTRACT)
    try:
        q,audit=evolve(np.vstack([left if i<n//2 else right for i in range(n)]),5e-5,cfl=.15); p=np.array([primitive(cell,CONTRACT)["pressure"] for cell in q])
        return {"N":n,"status":"FINITE_NUMERICAL_STRESS_TEST_NOT_VALIDATION","pressure_range_pa":[float(p.min()),float(p.max())],"alpha_range":[float(q[:,0].min()),float(q[:,0].max())],**audit}
    except Exception as error:
        return {"N":n,"status":"WITHHELD_"+type(error).__name__,"detail":str(error)}


def main():
    contacts=[contact(n,t,u) for n in (40,80,160) for t in (250.,200.) for u in (0.,15.)]
    pure=[acoustic(n,1.,(300.,300.)) for n in (80,160,320)]
    mixed=[acoustic(n,.5,(300.,280.)) for n in (80,160,320)]
    jumps=[pressure_jump(n) for n in (80,160)]
    record={"candidate":"v27_hllc_phase_compatible","contract_sha256":CONTRACT.fingerprint,"disclosure":{"physical_validation":False,"NH3_property_package":False,"release_or_receptor_validity":False,"qualification":False,"clipping_or_redistribution":"none; invalid states are withheld"},"contact_cases":contacts,"contact_gate_all_passed":all(item["passed"] for item in contacts),"pure_material_acoustic_cases":pure,"pure_material_alpha_invariance_all_passed":all(item["passed_pure_alpha_invariance"] for item in pure),"mixed_acoustic_cases":mixed,"pressure_difference_cases":jumps,"interpretation":["Finite results are numerical diagnostics, not validation.","Passing a prescribed ideal-gas contact proves neither NH3-air miscible mixing nor a field release model."]}
    path=ROOT/"phase_compatible_hllc_audit.json"; path.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps({"audit":str(path),"contact_all":record["contact_gate_all_passed"],"pure_alpha_all":record["pure_material_alpha_invariance_all_passed"],"mixed":[x["status"] for x in mixed],"jump":[x["status"] for x in jumps]},indent=2))

if __name__ == "__main__": main()
