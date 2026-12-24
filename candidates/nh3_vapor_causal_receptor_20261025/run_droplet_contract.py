"""Run isolated NH3-droplet software/ledger fixtures, not a spray field model."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time


HERE = Path(__file__).resolve().parent
STUDY = Path(os.environ.get(
    "RESS_STUDY_ROOT", r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가",
))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from nh3_droplet_evaporation import (
    DryAirAmbient, DropletScopeError, LiquidNH3, NH3DryAirDroplet, flash_entrained_bin, legacy_gas_handoff,
    run_independent_bins,
)


SPEC_PATH = HERE / "droplet_contract_spec.json"
ENERGY_AUDIT = Path(os.environ.get(
    "RESS_NATIVE_VAPOR_ENERGY_AUDIT",
    STUDY / "results/ress_revision_20261024/native_vapor_reference_energy_audit_20261025.json",
))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ready(value):
    if isinstance(value, Path): return str(value)
    if isinstance(value, dict): return {str(k): ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [ready(v) for v in value]
    return value


def objects(spec):
    return DryAirAmbient(**spec["ambient"]), LiquidNH3(**spec["liquid"])


def no_evaporation(spec):
    ambient, liquid = objects(spec)
    model = NH3DryAirDroplet(liquid, ambient, initial_diameter_m=spec["initial_diameter_m"], thermal_mode="no_evaporation")
    result = model.run(until_s=1.0, dt_s=0.01)
    assert result["state"]["vapour_mass_kg"] == 0.0
    assert abs(result["energy_residual_J"]) <= spec["pass_criteria"]["energy_residual_abs_J_max"]
    return result


def latent_heat_limited(spec):
    ambient, base = objects(spec)
    liquid = LiquidNH3(**(vars(base) | {"minimum_temperature_K": base.temperature_K}))
    model = NH3DryAirDroplet(liquid, ambient, initial_diameter_m=spec["initial_diameter_m"], mass_transfer_multiplier=1.0e8)
    coefficient = model.coefficients()
    step = model.step(1.0e-3)
    expected = coefficient["convective_heat_rate_W"] / liquid.latent_heat_J_kg
    assert math.isclose(step.mass_rate_kg_s, expected, rel_tol=1e-12)
    assert math.isclose(step.state.temperature_K, liquid.temperature_K, abs_tol=1e-12)
    assert abs(step.energy_residual_J) <= spec["pass_criteria"]["energy_residual_abs_J_max"]
    return {"result": vars(step.state), "diffusion_mass_rate_kg_s": coefficient["diffusion_mass_rate_kg_s"],
            "latent_heat_limited_rate_kg_s": step.mass_rate_kg_s,
            "convective_heat_rate_W": coefficient["convective_heat_rate_W"], "energy_residual_J": step.energy_residual_J}


def d2_refinement(spec):
    ambient, liquid = objects(spec)
    results = []
    for dt in (0.01, 0.005, 0.0025):
        model = NH3DryAirDroplet(liquid, ambient, initial_diameter_m=spec["initial_diameter_m"], thermal_mode="isothermal_prescribed")
        run = model.run(until_s=0.5, dt_s=dt)
        d2 = [row["diameter_m"]**2 for row in run["steps"]]
        slopes = [(d2[i + 1] - d2[i]) / dt for i in range(len(d2) - 1)]
        average = sum(slopes) / len(slopes)
        nonuniformity = max(abs(x-average) for x in slopes) / abs(average)
        assert nonuniformity <= spec["pass_criteria"]["d2_slope_nonuniformity_max"]
        assert abs(run["energy_residual_J"]) <= spec["pass_criteria"]["energy_residual_abs_J_max"]
        results.append({"dt_s": dt, "final_diameter_m": run["final_diameter_m"],
                        "d2_slope_m2_s": average, "d2_slope_nonuniformity": nonuniformity,
                        "energy_residual_J": run["energy_residual_J"]})
    finest = results[-1]["final_diameter_m"]
    for row in results:
        row["final_diameter_relative_delta_to_finest"] = (row["final_diameter_m"] - finest) / finest
        assert abs(row["final_diameter_relative_delta_to_finest"]) <= spec["pass_criteria"]["refinement_final_diameter_relative_delta_max"]
    return {"rows": results, "interpretation": "idealized isothermal d2-law limit; not a spray prediction"}


def bins(spec):
    ambient, liquid = objects(spec)
    result = run_independent_bins([(5e-4, 3), (1e-3, 2)], liquid=liquid, ambient=ambient, until_s=0.1, dt_s=0.005)
    assert abs(result["NH3_mass_residual_kg"]) <= spec["pass_criteria"]["bin_mass_residual_abs_kg_max"]
    assert abs(result["energy_residual_J"]) <= spec["pass_criteria"]["energy_residual_abs_J_max"]
    return result


def flash_adapter(spec):
    ambient, liquid = objects(spec)
    # This is a schema/ledger fixture shaped like conservative_flash_partition
    # output.  Diameter is deliberately prescribed rather than inferred.
    adapted = flash_entrained_bin(
        flash_bin={"entrained_liquid_kg": 1.2e-6, "entrained_liquid_enthalpy_J": -0.8,
                   "captured_liquid_kg": 0.7e-6}, diameter_m=5e-4, liquid=liquid,
    )
    result = run_independent_bins([(adapted["diameter_m"], adapted["multiplicity"])], liquid=liquid,
                                  ambient=ambient, until_s=0.1, dt_s=0.005)
    assert abs(result["NH3_mass_residual_kg"]) <= spec["pass_criteria"]["bin_mass_residual_abs_kg_max"]
    return {"adapted_flash_bin": adapted, "evaporation": result,
            "interpretation": "ledger/schema adapter only; flash quality, diameter and capture remain external inputs"}


def dry_air_sweep(spec):
    rows = []
    # These are numerical support probes with deliberately supplied, fixed
    # transport/p_sat inputs.  They are not a validated NH3 property sweep.
    for diameter in (2.5e-4, 5e-4, 1e-3):
        for tg, tl in ((280.0, 210.0), (300.0, 220.0), (320.0, 230.0)):
            ambient, base = objects(spec)
            ambient = DryAirAmbient(**(vars(ambient) | {"temperature_K": tg}))
            liquid = LiquidNH3(**(vars(base) | {"temperature_K": tl}))
            model = NH3DryAirDroplet(liquid, ambient, initial_diameter_m=diameter)
            run = model.run(until_s=0.05, dt_s=0.0025)
            assert abs(run["energy_residual_J"]) <= spec["pass_criteria"]["energy_residual_abs_J_max"]
            rows.append({"diameter_m": diameter, "ambient_temperature_K": tg,
                         "liquid_temperature_K": tl, "relative_humidity": 0.0,
                         "final_diameter_m": run["final_diameter_m"],
                         "vapour_mass_kg": run["state"]["vapour_mass_kg"],
                         "energy_residual_J": run["energy_residual_J"]})
    return {"rows": rows, "interpretation": "dry-air numerical support only; p_sat/properties are fixture inputs, not calibrated correlations"}


def wet_air_rejection(spec):
    ambient, liquid = objects(spec)
    rejected = []
    for humidity in (1e-6, 0.1, 1.0):
        try:
            candidate = DryAirAmbient(**(vars(ambient) | {"relative_humidity": humidity}))
            NH3DryAirDroplet(liquid, candidate, initial_diameter_m=spec["initial_diameter_m"])
        except DropletScopeError as exc:
            rejected.append({"relative_humidity": humidity, "status": str(exc)})
        else:
            raise AssertionError(f"wet air unexpectedly accepted at RH={humidity}")
    return {"accepted_relative_humidity": 0.0, "rejected": rejected,
            "interpretation": "wet-air NH3 absorption/condensation/fog is deliberately unimplemented"}


def reference_bridge(spec):
    if not ENERGY_AUDIT.is_file():
        raise FileNotFoundError(f"native reference-energy audit missing: {ENERGY_AUDIT}")
    audit = json.loads(ENERGY_AUDIT.read_text(encoding="utf-8"))
    row = next(item for item in audit["rows"] if item["temperature_K"] == 240.0)
    # The two sensible enthalpies are already referenced to Tamb in this audit,
    # so their declared reference offset is zero.  Their caloric difference is
    # only recorded, never silently added as a conversion offset.
    handoff = legacy_gas_handoff(
        vapour_nh3_kg=1.0, vapour_enthalpy_J=row["CoolProp_vapour_sensible_enthalpy_J_kg"],
        carrier_mass_kg=1.0, carrier_enthalpy_J=0.0,
        vapour_reference_offset_to_legacy_J_kg=0.0,
        legacy_vapour_sensible_enthalpy_J_kg=row["legacy_sensible_enthalpy_J_kg"],
        eos_vapour_sensible_enthalpy_J_kg=row["CoolProp_vapour_sensible_enthalpy_J_kg"],
    )
    assert handoff["caloric_discrepancy_applied_as_offset"] is False
    return {"native_energy_audit_sha256": sha256(ENERGY_AUDIT), "native_energy_audit_scope": audit["scope"],
            "selected_audit_row": row, "bridge": handoff,
            "interpretation": "reference offset and caloric discrepancy are distinct; neither is a concentration-error estimate"}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("all", "no_evaporation", "latent_heat_limited", "d2_refinement", "bins", "flash_adapter", "dry_air_sweep", "wet_air_rejection", "reference_bridge"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
    work = {"no_evaporation": no_evaporation, "latent_heat_limited": latent_heat_limited,
            "d2_refinement": d2_refinement, "bins": bins, "flash_adapter": flash_adapter,
            "dry_air_sweep": dry_air_sweep, "wet_air_rejection": wet_air_rejection,
            "reference_bridge": reference_bridge}
    names = list(work) if args.case == "all" else [args.case]
    started = time.perf_counter()
    payload = {"status": "DROPLET_CONTRACT_PASSED_NOT_SPRAY_OR_FIELD_VALIDATED", "schema": spec["schema"],
               "requested_case": args.case, "results": {name: work[name](spec) for name in names},
               "fixture_sha256": sha256(SPEC_PATH),
               "candidate_sha256": {str(path): sha256(path) for path in (HERE / "nh3_droplet_evaporation.py", HERE / "run_droplet_contract.py", HERE / "droplet_contract_spec.json")},
               "elapsed_s": time.perf_counter() - started,
               "qualification": {"single_droplet_or_independent_bin_ledger": True,
                                 "spray_size_distribution": False, "capture_or_rainout": False,
                                 "wet_air_water_absorption_or_fog": False, "gas_to_PSS_state_validated": False,
                                 "receptor_concentration_or_experiment": False}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(ready(payload), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(payload["status"], args.output, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
