"""Independent-reference and contract-rejection checks for v28."""
from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path

import CoolProp.CoolProp as CP
from CoolProp import AbstractState

from nh3_air_gas_properties import (
    GasOnlyInput,
    PropertyContractError,
    P_IDEAL_REFERENCE_PA,
    R_SPECIFIC,
    T_REFERENCE_K,
    _shomate_cp_mass_nh3,
    _shomate_h_mass_nh3,
    backend_identity,
    contract_fingerprint,
    properties,
)

ROOT = Path(__file__).resolve().parent


def pure_nh3_comparisons():
    rows = []
    for temperature in (298.15, 350.0, 400.0, 500.0):
        for pressure in (101325.0, 250000.0, 500000.0):
            phase = CP.PhaseSI("T", temperature, "P", pressure, "Ammonia")
            if phase not in ("gas", "supercritical_gas"):
                rows.append({"T_K": temperature, "P_Pa": pressure, "status": "WITHHELD_NON_GAS_REFERENCE_STATE", "phase": phase})
                continue
            rho_eos = CP.PropsSI("Dmass", "T", temperature, "P", pressure, "Ammonia")
            rho_ideal = pressure / (R_SPECIFIC["NH3"] * temperature)
            cp_eos = CP.PropsSI("Cpmass", "T", temperature, "P", pressure, "Ammonia")
            cp_ideal = _shomate_cp_mass_nh3(temperature)
            # Compare a temperature increment at the same pressure.  This
            # removes arbitrary absolute enthalpy zeros and pressure-reference
            # offsets from the ideal-vs-EOS comparison.
            h_eos_increment = CP.PropsSI("Hmass", "T", temperature, "P", pressure, "Ammonia") - CP.PropsSI("Hmass", "T", T_REFERENCE_K, "P", pressure, "Ammonia")
            h_ideal_increment = _shomate_h_mass_nh3(temperature)
            rows.append({
                "T_K": temperature, "P_Pa": pressure, "status": "GAS_REFERENCE_COMPARISON", "phase": phase,
                "rho_ideal_kg_m3": rho_ideal, "rho_HEOS_kg_m3": rho_eos,
                "rho_relative_difference": abs(rho_ideal - rho_eos) / rho_eos,
                "cp_Shimate_ideal_j_kg_k": cp_ideal, "cp_HEOS_j_kg_k": cp_eos,
                "cp_relative_difference": abs(cp_ideal - cp_eos) / cp_eos,
                "h_increment_Shimate_j_kg": h_ideal_increment, "h_increment_HEOS_j_kg": h_eos_increment,
                "h_increment_relative_difference": None if abs(h_eos_increment) < 1e-9 else abs(h_ideal_increment - h_eos_increment) / abs(h_eos_increment),
            })
    return rows


def direct_mixture_backend_probe():
    try:
        state = AbstractState("HEOS", "Ammonia&Air")
        state.set_mole_fractions([0.1, 0.9])
        state.update(CP.PT_INPUTS, 101325.0, 300.0)
        return {"status": "UNEXPECTED_DIRECT_NH3_AIR_MIXTURE_AVAILABLE", "density_kg_m3": state.rhomass()}
    except Exception as error:
        return {"status": "EXPECTED_DIRECT_NH3_AIR_MIXTURE_UNAVAILABLE", "error_type": type(error).__name__, "detail": str(error)}


def mixture_extremes():
    cases = []
    for y_nh3 in (0.0, 1e-6, 0.01, 0.50, 0.99, 1.0):
        output = properties(GasOnlyInput(temperature_k=300.0, pressure_pa=101325.0, mass_fractions={"NH3": y_nh3, "air": 1.0 - y_nh3}))
        expected_u = output.enthalpy_increment_j_kg_from_298_15_k - output.gas_constant_j_kg_k * (output.temperature_k - T_REFERENCE_K)
        cases.append({
            "mass_fraction_NH3": y_nh3, "properties": asdict(output),
            "h_u_reference_identity_absolute_error": abs(output.internal_energy_increment_j_kg_from_298_15_k - expected_u),
            "cp_minus_cv_minus_R_absolute_error": abs(output.cp_j_kg_k - output.cv_j_kg_k - output.gas_constant_j_kg_k),
            "rho_ideal_identity_absolute_error": abs(output.density_kg_m3 - output.pressure_pa / (output.gas_constant_j_kg_k * output.temperature_k)),
        })
    return cases


def rejection_cases():
    base = {"temperature_k": 300.0, "pressure_pa": 101325.0, "mass_fractions": {"NH3": 0.1, "air": 0.9}}
    scenarios = {
        "declared_liquid": {"declared_source_phase": "liquid"},
        "liquid_flag": {"has_liquid": True},
        "aerosol_flag": {"has_aerosol": True},
        "water_flag": {"has_water": True},
        "ice_flag": {"has_ice": True},
        "temperature_below_audited_range": {"temperature_k": 275.0},
        "pressure_above_contract": {"pressure_pa": 1100000.0},
        "near_pure_nh3_saturation": {"temperature_k": 298.15, "pressure_pa": 1000000.0, "mass_fractions": {"NH3": 1.0, "air": 0.0}},
        "unsupported_species": {"mass_fractions": {"NH3": 0.1, "air": 0.8, "water": 0.1}},
    }
    results = []
    for name, update in scenarios.items():
        kwargs = dict(base); kwargs.update(update)
        try:
            properties(GasOnlyInput(**kwargs))
            results.append({"case": name, "status": "UNEXPECTEDLY_ACCEPTED"})
        except PropertyContractError as error:
            results.append({"case": name, "status": "REJECTED_AS_DESIGNED", "reason": str(error)})
    return results


def main():
    pure = pure_nh3_comparisons()
    mixtures = mixture_extremes()
    rejections = rejection_cases()
    successful_pure = [row for row in pure if row["status"] == "GAS_REFERENCE_COMPARISON"]
    output = {
        "candidate": "v28_nh3_air_gas_property_contract",
        "contract_sha256": contract_fingerprint(),
        "backend": backend_identity(),
        "disclosure": {
            "NH3_air_mixture_EOS": "unavailable in installed HEOS; not substituted by an unlabelled real-mixture result",
            "mixture_model": "calorically ideal NH3-air gas approximation only",
            "reference_state": "species h(298.15 K)=0; comparisons use enthalpy increments",
            "physical_validation": False,
            "source_handoff_approval": False,
            "field_concentration_approval": False,
        },
        "pure_NH3_ideal_vs_HEOS": pure,
        "direct_NH3_air_backend_probe": direct_mixture_backend_probe(),
        "mixture_composition_extremes": mixtures,
        "phase_and_source_rejections": rejections,
        "summary": {
            "gas_reference_comparisons": len(successful_pure),
            "max_rho_relative_difference": max(row["rho_relative_difference"] for row in successful_pure),
            "max_cp_relative_difference": max(row["cp_relative_difference"] for row in successful_pure),
            "max_h_increment_relative_difference_nonzero": max(row["h_increment_relative_difference"] for row in successful_pure if row["h_increment_relative_difference"] is not None),
            "all_rejection_cases_rejected": all(row["status"] == "REJECTED_AS_DESIGNED" for row in rejections),
            "all_composition_identity_checks_passed": all(case["h_u_reference_identity_absolute_error"] == 0.0 and case["cp_minus_cv_minus_R_absolute_error"] < 1e-10 and case["rho_ideal_identity_absolute_error"] == 0.0 for case in mixtures),
        },
    }
    path = ROOT / "nh3_air_gas_property_audit.json"
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"audit": str(path), **output["summary"], "direct_mixture_status": output["direct_NH3_air_backend_probe"]["status"]}, indent=2))


if __name__ == "__main__":
    main()
