"""CFL sensitivity for the limited v27 long moving-contact diagnostic."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from phase_compatible_hllc import Contract, Material, advance_periodic, primitive, state_from_common_pressure

ROOT = Path(__file__).resolve().parent
P0 = 101325.0
U0 = 15.0
DISTANCES = (0.003, 0.025, 0.10, 0.50, 1.00)


def model_contract():
    return Contract(
        materials=(Material("air_verification", 287.0, 718.0, 1000.0), Material("nh3_verification", 488.0, 1693.0, -2000.0)),
        reference_temperature_k=300.0,
        reference_id="v27_CFL_diagnosis_standard_offset_only",
    )


def maximum_speed(field, contract):
    return max(abs(primitive(cell, contract)["velocity"]) + primitive(cell, contract)["sound_speed"] for cell in field)


def state_metrics(field, contract, conserved_initial, alpha_initial):
    prim = [primitive(cell, contract) for cell in field]
    pressure = np.array([cell["pressure"] for cell in prim])
    velocity = np.array([cell["velocity"] for cell in prim])
    alpha = field[:, 0]
    residual = np.abs(field[:, 1:].sum(axis=0) - conserved_initial) / np.maximum(np.abs(conserved_initial), 1.0)
    return {
        "pressure_error_max_pa": float(np.max(np.abs(pressure - P0))),
        "pressure_error_relative_max": float(np.max(np.abs(pressure - P0)) / P0),
        "velocity_error_max_m_s": float(np.max(np.abs(velocity - U0))),
        "alpha_range": [float(alpha.min()), float(alpha.max())],
        "alpha_sum_relative_change": float(abs(alpha.sum() - alpha_initial) / max(abs(alpha_initial), 1.0)),
        "relative_residual_m1_m2_momentum_energy": residual.tolist(),
    }


def run(n, cfl):
    contract = model_contract()
    left = state_from_common_pressure(alpha=1.0, pressure_pa=P0, temperatures_k=(300.0, 250.0), velocity_m_s=U0, contract=contract)
    right = state_from_common_pressure(alpha=0.0, pressure_pa=P0, temperatures_k=(300.0, 250.0), velocity_m_s=U0, contract=contract)
    field = np.vstack([left if index < n // 2 else right for index in range(n)])
    initial_conserved = field[:, 1:].sum(axis=0)
    initial_alpha = float(field[:, 0].sum())
    dx = 1.0 / n
    time_s = 0.0
    steps = 0
    cfl_seen = 0.0
    checks = []
    try:
        for distance in DISTANCES:
            target = distance / U0
            while time_s < target - 1e-15:
                dt = min(cfl * dx / maximum_speed(field, contract), target - time_s)
                result = advance_periodic(field, dx_m=dx, dt_s=dt, contract=contract)
                field = result["field"]
                time_s += dt
                steps += 1
                cfl_seen = max(cfl_seen, result["CFL"])
            checks.append({"translation_distance_m": distance, "time_s": time_s, "cell_translations": distance / dx, **state_metrics(field, contract, initial_conserved, initial_alpha)})
        return {"N": n, "requested_CFL": cfl, "observed_CFL_max": cfl_seen, "steps": steps, "status": "FINITE_NUMERICAL_DIAGNOSIS_ONLY", "checkpoints": checks}
    except Exception as error:
        return {"N": n, "requested_CFL": cfl, "status": "WITHHELD_" + type(error).__name__, "detail": str(error), "steps_before_withhold": steps, "time_s": time_s}


def pairs(records):
    indexed = {(record["N"], record["requested_CFL"]): record for record in records if record["status"].startswith("FINITE")}
    output = []
    for n in (10, 20):
        coarse = indexed.get((n, 0.2))
        fine = indexed.get((n, 0.1))
        if not coarse or not fine:
            continue
        for index, distance in enumerate(DISTANCES):
            a, b = coarse["checkpoints"][index], fine["checkpoints"][index]
            output.append({
                "N": n,
                "translation_distance_m": distance,
                "pressure_error_pa_CFL_02": a["pressure_error_max_pa"],
                "pressure_error_pa_CFL_01": b["pressure_error_max_pa"],
                "velocity_error_m_s_CFL_02": a["velocity_error_max_m_s"],
                "velocity_error_m_s_CFL_01": b["velocity_error_max_m_s"],
                "alpha_drift_CFL_02": a["alpha_sum_relative_change"],
                "alpha_drift_CFL_01": b["alpha_sum_relative_change"],
                "residual_CFL_02": a["relative_residual_m1_m2_momentum_energy"],
                "residual_CFL_01": b["relative_residual_m1_m2_momentum_energy"],
            })
    return output


def main():
    records = [run(n, cfl) for n in (10, 20) for cfl in (0.2, 0.1)]
    output = {
        "candidate": "v27_hllc_phase_compatible_CFL_diagnosis",
        "scope": "Ideal-gas prescribed moving-contact numerical sensitivity only; no validation or strict-gate replacement.",
        "disclosure": {"physical_validation": False, "NH3_air_model": False, "clipping_or_repair": "none", "strict_contact_gate_changed": False},
        "records": records,
        "paired_CFL_comparison": pairs(records),
        "interpretation": [
            "CFL sensitivity distinguishes this formulation's time-discretisation behaviour only.",
            "Finite and conservative outputs do not establish field release, miscibility, buoyancy, source handoff, or receptor validity.",
        ],
    }
    path = ROOT / "cfl_contact_diagnosis_audit.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"audit": str(path), "records": [{"N": r["N"], "CFL": r["requested_CFL"], "status": r["status"], "steps": r.get("steps")} for r in records]}, indent=2))


if __name__ == "__main__":
    main()
