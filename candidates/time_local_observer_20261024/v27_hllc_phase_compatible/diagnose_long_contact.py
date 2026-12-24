"""Long-translation numerical diagnosis for v27; does not alter its strict gate."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from phase_compatible_hllc import Contract, Material, advance_periodic, primitive, state_from_common_pressure

ROOT = Path(__file__).resolve().parent
P0 = 101325.0
U0 = 15.0
CHECK_DISTANCES_M = (0.003, 0.025, 0.10, 0.50, 1.00)


def contract(offset_mode):
    references = {
        "standard": (1000.0, -2000.0),
        "zero": (0.0, 0.0),
        "large_opposed_1e7": (1.0e7, -1.0e7),
    }
    air_ref, nh3_ref = references[offset_mode]
    return Contract(
        materials=(Material("air_verification", 287.0, 718.0, air_ref), Material("nh3_verification", 488.0, 1693.0, nh3_ref)),
        reference_temperature_k=300.0,
        reference_id="long_contact_numerical_diagnosis_" + offset_mode,
    )


def max_speed(field, model_contract):
    return max(abs(primitive(cell, model_contract)["velocity"]) + primitive(cell, model_contract)["sound_speed"] for cell in field)


def snapshot(field, model_contract, initial_conserved, initial_alpha_sum):
    values = [primitive(cell, model_contract) for cell in field]
    pressure = np.array([value["pressure"] for value in values])
    velocity = np.array([value["velocity"] for value in values])
    masses = np.asarray(field)[:, 1:3]
    conserved = np.asarray(field)[:, 1:].sum(axis=0)
    relative_conservation = np.abs(conserved - initial_conserved) / np.maximum(np.abs(initial_conserved), 1.0)
    alpha = np.asarray(field)[:, 0]
    return {
        "pressure_error_max_pa": float(np.max(np.abs(pressure - P0))),
        "pressure_error_relative_max": float(np.max(np.abs(pressure - P0)) / P0),
        "pressure_range_pa": [float(pressure.min()), float(pressure.max())],
        "velocity_error_max_m_s": float(np.max(np.abs(velocity - U0))),
        "alpha_range": [float(alpha.min()), float(alpha.max())],
        "phase_mass_min_kg_m3": [float(masses[:, 0].min()), float(masses[:, 1].min())],
        "conservation_relative": relative_conservation.tolist(),
        "alpha_sum_relative_change": float(abs(alpha.sum() - initial_alpha_sum) / max(abs(initial_alpha_sum), 1.0)),
    }


def run_case(*, n, right_temperature_k, offset_mode):
    model_contract = contract(offset_mode)
    left = state_from_common_pressure(alpha=1.0, pressure_pa=P0, temperatures_k=(300.0, right_temperature_k), velocity_m_s=U0, contract=model_contract)
    right = state_from_common_pressure(alpha=0.0, pressure_pa=P0, temperatures_k=(300.0, right_temperature_k), velocity_m_s=U0, contract=model_contract)
    field = np.vstack([left if i < n // 2 else right for i in range(n)])
    dx = 1.0 / n
    initial_conserved = field[:, 1:].sum(axis=0)
    initial_alpha_sum = float(field[:, 0].sum())
    time_s = 0.0
    steps = 0
    cfl_max = 0.0
    checkpoints = []
    try:
        for distance in CHECK_DISTANCES_M:
            target_time = distance / U0
            while time_s < target_time - 1e-15:
                dt = min(0.20 * dx / max_speed(field, model_contract), target_time - time_s)
                update = advance_periodic(field, dx_m=dx, dt_s=dt, contract=model_contract)
                field = update["field"]
                time_s += dt
                steps += 1
                cfl_max = max(cfl_max, update["CFL"])
            checkpoints.append({"translation_distance_m": distance, "time_s": time_s, "cell_translations": distance / dx, **snapshot(field, model_contract, initial_conserved, initial_alpha_sum)})
        return {
            "N": n, "right_temperature_k": right_temperature_k, "offset_mode": offset_mode,
            "contract_sha256": model_contract.fingerprint, "status": "FINITE_NUMERICAL_DIAGNOSIS_ONLY",
            "steps": steps, "cfl_max": cfl_max, "checkpoints": checkpoints,
        }
    except Exception as error:
        return {"N": n, "right_temperature_k": right_temperature_k, "offset_mode": offset_mode, "status": "WITHHELD_" + type(error).__name__, "detail": str(error), "steps_before_withhold": steps, "time_s": time_s}


def comparable_pressure_differences(records):
    by_key = {(record["N"], record["right_temperature_k"], record["offset_mode"]): record for record in records if record["status"].startswith("FINITE")}
    comparisons = []
    for n in (10,):
        for temperature in (250.0,):
            standard = by_key.get((n, temperature, "standard"))
            zero = by_key.get((n, temperature, "zero"))
            large = by_key.get((n, temperature, "large_opposed_1e7"))
            if not standard or not zero or not large:
                continue
            for index, distance in enumerate(CHECK_DISTANCES_M):
                base = standard["checkpoints"][index]["pressure_error_max_pa"]
                comparisons.append({
                    "N": n, "right_temperature_k": temperature, "translation_distance_m": distance,
                    "standard_minus_zero_abs_pressure_error_pa": abs(base - zero["checkpoints"][index]["pressure_error_max_pa"]),
                    "large_minus_standard_abs_pressure_error_pa": abs(large["checkpoints"][index]["pressure_error_max_pa"] - base),
                    "standard_pressure_error_pa": base,
                    "large_pressure_error_pa": large["checkpoints"][index]["pressure_error_max_pa"],
                })
    return comparisons


def main():
    # Small N=10 performs a full 1-m periodic translation for the three
    # reference offsets. N=20 repeats the standard material pair, exposing
    # grid/time growth while keeping this diagnosis bounded.
    records = [
        run_case(n=10, right_temperature_k=250.0, offset_mode="standard"),
        run_case(n=10, right_temperature_k=250.0, offset_mode="zero"),
        run_case(n=10, right_temperature_k=250.0, offset_mode="large_opposed_1e7"),
        run_case(n=10, right_temperature_k=200.0, offset_mode="standard"),
        run_case(n=20, right_temperature_k=250.0, offset_mode="standard"),
    ]
    output = {
        "candidate": "v27_hllc_phase_compatible_long_contact_diagnosis",
        "scope": "Numerical root-cause diagnosis only; existing strict v27 gate remains unchanged.",
        "disclosure": {"physical_validation": False, "NH3_air_claim": False, "field_or_receptor_validity": False, "clipping_or_correction": "none"},
        "records": records,
        "offset_comparisons_N10": comparable_pressure_differences(records),
        "interpretation": [
            "One periodic translation is a numerical transport stress test, not a release calculation.",
            "Absolute pressure error, its distance history, and reference-offset sensitivity distinguish roundoff/cancellation from observable growth only for this limited formulation.",
            "No result here changes the strict 1e-10 relative contact gate in phase_compatible_hllc_audit.json.",
        ],
    }
    path = ROOT / "long_contact_diagnosis_audit.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    finite = [record for record in records if record["status"].startswith("FINITE")]
    final_errors = [record["checkpoints"][-1]["pressure_error_max_pa"] for record in finite]
    print(json.dumps({"audit": str(path), "finite_records": len(finite), "total_records": len(records), "one_period_pressure_error_pa_minmax": [min(final_errors), max(final_errors)]}, indent=2))


if __name__ == "__main__":
    main()
