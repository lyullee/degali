"""Negative-control diagnostics for the limited Kapila-style alpha split.

These are equation/property checks only.  They do not validate ammonia release,
dispersion, receptors, or any field package.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

from kapila_alpha_split import Contract, Material, advance_periodic, primitive, state_from_common_pressure


ROOT = Path(__file__).resolve().parent
CONTRACT = Contract(
    materials=(
        Material("air_verification", 287.0, 718.0, 1000.0),
        Material("nh3_verification", 488.0, 1693.0, -2000.0),
    ),
    reference_temperature_k=300.0,
    reference_id="ideal_gas_verification_only_not_a_property_package",
)
P0 = 101325.0


def totals(field):
    return np.asarray(field, float)[:, 1:].sum(axis=0)


def normalized_residual(before, after):
    scale = np.maximum(np.abs(before), 1.0)
    return np.abs(after - before) / scale


def max_speed(field):
    return max(abs(primitive(cell, CONTRACT)["u"]) + primitive(cell, CONTRACT)["wood_c"] for cell in field)


def evolve(field, *, final_time_s, cfl=0.20):
    field = np.asarray(field, float).copy()
    n = len(field)
    dx = 1.0 / n
    initial = totals(field)
    t = 0.0
    steps = 0
    cfl_seen = 0.0
    alpha_sum_seen = 0.0
    while t < final_time_s - 1e-16:
        dt = min(cfl * dx / max_speed(field), final_time_s - t)
        result = advance_periodic(field, dx_m=dx, dt_s=dt, contract=CONTRACT)
        field = result["field"]
        t += dt
        steps += 1
        cfl_seen = max(cfl_seen, result["CFL"])
        alpha_sum_seen = max(alpha_sum_seen, abs(result["alpha_sum_change"]))
    return {
        "field": field,
        "time_s": t,
        "steps": steps,
        "cfl_max": cfl_seen,
        "conservation_relative": normalized_residual(initial, totals(field)).tolist(),
        "alpha_sum_step_change_max": alpha_sum_seen,
    }


def pressure_array(field):
    return np.array([primitive(cell, CONTRACT)["p"] for cell in field])


def contact_case(n, right_temperature_k, velocity_m_s):
    left = state_from_common_pressure(alpha=1.0, pressure_pa=P0, temperatures_k=(300.0, right_temperature_k), velocity_m_s=velocity_m_s, contract=CONTRACT)
    right = state_from_common_pressure(alpha=0.0, pressure_pa=P0, temperatures_k=(300.0, right_temperature_k), velocity_m_s=velocity_m_s, contract=CONTRACT)
    field = np.vstack([left if i < n // 2 else right for i in range(n)])
    try:
        out = evolve(field, final_time_s=2.0e-4)
        p = pressure_array(out["field"])
        a = out["field"][:, 0]
        defect = float(np.max(np.abs(p - P0)) / P0)
        return {
            "N": n, "right_temperature_k": right_temperature_k, "velocity_m_s": velocity_m_s,
            "status": "FINITE", "pressure_relative_defect": defect,
            "conservation_relative": out["conservation_relative"],
            "alpha_min": float(a.min()), "alpha_max": float(a.max()), "steps": out["steps"], "cfl_max": out["cfl_max"],
            "passed_contact_gate": bool(defect <= 1e-10 and max(out["conservation_relative"]) <= 1e-12 and a.min() >= -1e-12 and a.max() <= 1.0 + 1e-12),
        }
    except Exception as exc:
        return {
            "N": n, "right_temperature_k": right_temperature_k, "velocity_m_s": velocity_m_s,
            "status": "WITHHELD_" + type(exc).__name__, "detail": str(exc), "passed_contact_gate": False,
        }


def acoustic_case(n, *, alpha, temperature_pair, amplitude_pa=500.0):
    x = (np.arange(n) + 0.5) / n
    p = P0 + amplitude_pa * np.sin(2.0 * np.pi * x)
    field = np.vstack([
        state_from_common_pressure(alpha=alpha, pressure_pa=float(pi), temperatures_k=temperature_pair, velocity_m_s=0.0, contract=CONTRACT)
        for pi in p
    ])
    initial_alpha = field[:, 0].copy()
    try:
        out = evolve(field, final_time_s=1.0e-4, cfl=0.20)
        final = out["field"]
        alpha_error = float(np.max(np.abs(final[:, 0] - initial_alpha)))
        prange = [float(pressure_array(final).min()), float(pressure_array(final).max())]
        return {
            "N": n, "alpha_initial": alpha, "status": "FINITE", "alpha_deviation_max": alpha_error,
            "pressure_range_pa": prange, "conservation_relative": out["conservation_relative"],
            "steps": out["steps"], "cfl_max": out["cfl_max"],
            "passed_pure_alpha_invariance": bool(alpha in (0.0, 1.0) and alpha_error <= 1e-12),
        }
    except Exception as exc:
        return {"N": n, "alpha_initial": alpha, "status": "WITHHELD_" + type(exc).__name__, "detail": str(exc)}


def pressure_difference_case(n):
    left = state_from_common_pressure(alpha=0.5, pressure_pa=P0 + 1000.0, temperatures_k=(300.0, 280.0), velocity_m_s=0.0, contract=CONTRACT)
    right = state_from_common_pressure(alpha=0.5, pressure_pa=P0 - 1000.0, temperatures_k=(300.0, 280.0), velocity_m_s=0.0, contract=CONTRACT)
    field = np.vstack([left if i < n // 2 else right for i in range(n)])
    try:
        out = evolve(field, final_time_s=5.0e-5, cfl=0.15)
        result = out["field"]
        return {
            "N": n, "status": "FINITE_NUMERICAL_STRESS_TEST_NOT_VALIDATION",
            "pressure_range_pa": [float(pressure_array(result).min()), float(pressure_array(result).max())],
            "alpha_range": [float(result[:, 0].min()), float(result[:, 0].max())],
            "conservation_relative": out["conservation_relative"], "steps": out["steps"], "cfl_max": out["cfl_max"],
        }
    except Exception as exc:
        return {"N": n, "status": "WITHHELD_" + type(exc).__name__, "detail": str(exc)}


def main():
    contacts = [contact_case(n, temp, u) for n in (40, 80, 160) for temp in (250.0, 200.0) for u in (0.0, 15.0)]
    pure = [acoustic_case(n, alpha=1.0, temperature_pair=(300.0, 300.0)) for n in (80, 160, 320)]
    mixed = [acoustic_case(n, alpha=0.5, temperature_pair=(300.0, 280.0)) for n in (80, 160, 320)]
    pressure_difference = [pressure_difference_case(n) for n in (80, 160)]
    output = {
        "candidate": "v26_kapila_alpha_split",
        "contract_sha256": CONTRACT.fingerprint,
        "disclosure": {
            "physical_validation": False,
            "field_release_or_receptor_validation": False,
            "NH3_property_package": False,
            "qualification": False,
            "corrections_or_clipping": "none; invalid states are withheld",
        },
        "contact_cases": contacts,
        "contact_gate_all_passed": all(c["passed_contact_gate"] for c in contacts),
        "pure_material_acoustic_cases": pure,
        "pure_material_alpha_invariance_all_passed": all(c.get("passed_pure_alpha_invariance", False) for c in pure),
        "mixed_acoustic_cases": mixed,
        "pressure_difference_cases": pressure_difference,
        "interpretation": [
            "A finite numerical result is not a validation result.",
            "The contact gate tests prescribed common-pressure contacts, not shocks, dense-gas release, or NH3-air physics.",
            "Mixed acoustic and pressure-difference tests are retained as stress tests even if they fail or are withheld.",
        ],
    }
    path = ROOT / "kapila_alpha_split_audit.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "audit": str(path), "contact_all": output["contact_gate_all_passed"],
        "pure_alpha_all": output["pure_material_alpha_invariance_all_passed"],
        "mixed_statuses": [x["status"] for x in mixed],
        "pressure_difference_statuses": [x["status"] for x in pressure_difference],
    }, indent=2))


if __name__ == "__main__":
    main()
