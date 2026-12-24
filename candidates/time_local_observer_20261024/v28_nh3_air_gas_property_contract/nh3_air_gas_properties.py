"""Gas-only NH3--air property adapter with explicit approximation boundaries.

It intentionally does not flash, convert, or accept liquid, aerosol, water or
ice source states.  The NH3--air mixture is calorically ideal by construction;
pure NH3 HEOS is used only as an independent comparison reference.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
import math
from typing import Mapping

import CoolProp.CoolProp as CP


R_UNIVERSAL = 8.31446261815324
T_REFERENCE_K = 298.15
T_MIN_K = 298.15
T_MAX_K = 500.0
P_MIN_PA = 50_000.0
P_MAX_PA = 1_000_000.0
P_IDEAL_REFERENCE_PA = 10_000.0
SPECIES = ("NH3", "air")
MOLAR_MASS = {"NH3": 0.01703052, "air": 0.02896546}
R_SPECIFIC = {name: R_UNIVERSAL / molecular_mass for name, molecular_mass in MOLAR_MASS.items()}


class PropertyContractError(ValueError):
    """Raised for an explicit contract/rejection condition, never repaired."""


@dataclass(frozen=True)
class GasOnlyInput:
    temperature_k: float
    pressure_pa: float
    mass_fractions: Mapping[str, float]
    declared_source_phase: str = "gas"
    has_liquid: bool = False
    has_aerosol: bool = False
    has_water: bool = False
    has_ice: bool = False


@dataclass(frozen=True)
class GasOnlyProperties:
    temperature_k: float
    pressure_pa: float
    mass_fractions: dict[str, float]
    mole_fractions: dict[str, float]
    molar_mass_kg_mol: float
    gas_constant_j_kg_k: float
    density_kg_m3: float
    cp_j_kg_k: float
    cv_j_kg_k: float
    enthalpy_increment_j_kg_from_298_15_k: float
    internal_energy_increment_j_kg_from_298_15_k: float
    declared_energy_reference: str
    phase_screen: str
    qualification: bool = False


# NIST Chemistry WebBook / Chase 1998 Shomate interval: 298--1400 K.
NH3_SHOMATE = {"A": 19.99563, "B": 49.77119, "C": -15.37599, "D": 1.921168, "E": 0.189174, "F": -53.30667, "H": -45.89806}


def backend_identity():
    return {
        "backend": "CoolProp",
        "version": CP.get_global_param_string("version"),
        "pure_NH3_backend": "HEOS",
        "pure_air_backend": "HEOS",
        "mixture_backend": "not_used; NH3-air binary interaction pair unavailable in installed HEOS",
        "independent_NH3_ideal_reference": "NIST SRD 69 Shomate (Chase 1998), 298--1400 K",
    }


def contract_fingerprint():
    return hashlib.sha256(json.dumps({
        "backend": backend_identity(), "T_range_K": [T_MIN_K, T_MAX_K], "P_range_Pa": [P_MIN_PA, P_MAX_PA],
        "reference_T_K": T_REFERENCE_K, "species": SPECIES, "model": "ideal_gas_NH3_air_mass_weighted_cp",
    }, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _finite_positive(value, name):
    if not math.isfinite(value) or value <= 0.0:
        raise PropertyContractError("INVALID_" + name)


def _normalise_mass_fractions(values: Mapping[str, float]):
    if set(values) != set(SPECIES):
        raise PropertyContractError("UNSUPPORTED_SPECIES_SET")
    result = {name: float(values[name]) for name in SPECIES}
    if not all(math.isfinite(value) and value >= 0.0 for value in result.values()):
        raise PropertyContractError("INVALID_MASS_FRACTIONS")
    total = math.fsum(result.values())
    if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-12):
        raise PropertyContractError("MASS_FRACTIONS_MUST_SUM_TO_ONE")
    return result


def _shomate_cp_mass_nh3(temperature_k):
    if not 298.0 <= temperature_k <= 1400.0:
        raise PropertyContractError("NH3_SHOMATE_RANGE_REJECTED")
    t = temperature_k / 1000.0
    c = NH3_SHOMATE
    cp_molar = c["A"] + c["B"] * t + c["C"] * t**2 + c["D"] * t**3 + c["E"] / t**2
    return cp_molar / MOLAR_MASS["NH3"]


def _shomate_h_mass_nh3(temperature_k):
    if not 298.0 <= temperature_k <= 1400.0:
        raise PropertyContractError("NH3_SHOMATE_RANGE_REJECTED")
    t = temperature_k / 1000.0
    c = NH3_SHOMATE
    h_molar_kj = c["A"] * t + c["B"] * t**2 / 2.0 + c["C"] * t**3 / 3.0 + c["D"] * t**4 / 4.0 - c["E"] / t + c["F"] - c["H"]
    reference_t = T_REFERENCE_K / 1000.0
    h_reference_kj = c["A"] * reference_t + c["B"] * reference_t**2 / 2.0 + c["C"] * reference_t**3 / 3.0 + c["D"] * reference_t**4 / 4.0 - c["E"] / reference_t + c["F"] - c["H"]
    return (h_molar_kj - h_reference_kj) * 1000.0 / MOLAR_MASS["NH3"]


def _air_cp0_mass(temperature_k):
    return CP.PropsSI("CP0MASS", "T", temperature_k, "P", P_IDEAL_REFERENCE_PA, "Air")


def _air_h_increment_mass(temperature_k):
    return CP.PropsSI("Hmass", "T", temperature_k, "P", P_IDEAL_REFERENCE_PA, "Air") - CP.PropsSI("Hmass", "T", T_REFERENCE_K, "P", P_IDEAL_REFERENCE_PA, "Air")


def _mole_fractions(mass_fractions):
    denominator = math.fsum(mass_fractions[name] / MOLAR_MASS[name] for name in SPECIES)
    return {name: (mass_fractions[name] / MOLAR_MASS[name]) / denominator for name in SPECIES}


def _phase_screen(temperature_k, pressure_pa, mole_fractions):
    if temperature_k < CP.PropsSI("Tcrit", "Ammonia"):
        saturation_pressure = CP.PropsSI("P", "T", temperature_k, "Q", 1, "Ammonia")
        ammonia_partial_pressure = mole_fractions["NH3"] * pressure_pa
        # This is a conservative pure-NH3 screening condition, not NH3-air VLE.
        if ammonia_partial_pressure >= 0.80 * saturation_pressure:
            raise PropertyContractError("NH3_NEAR_SATURATION_GAS_ONLY_REJECTED")
        return "subcritical_gas_screen: p_NH3 < 0.8*p_sat_pure_NH3; NH3-air_VLE_unmodelled"
    return "supercritical_temperature_gas_screen: no_liquid_model_or_NH3-air_VLE"


def properties(input_state: GasOnlyInput):
    if input_state.declared_source_phase != "gas":
        raise PropertyContractError("DECLARED_SOURCE_PHASE_NOT_GAS")
    if input_state.has_liquid:
        raise PropertyContractError("LIQUID_SOURCE_UNSUPPORTED")
    if input_state.has_aerosol:
        raise PropertyContractError("AEROSOL_SOURCE_UNSUPPORTED")
    if input_state.has_water:
        raise PropertyContractError("WATER_CONTAINING_SOURCE_UNSUPPORTED")
    if input_state.has_ice:
        raise PropertyContractError("ICE_CONTAINING_SOURCE_UNSUPPORTED")
    _finite_positive(input_state.temperature_k, "TEMPERATURE")
    _finite_positive(input_state.pressure_pa, "PRESSURE")
    if not T_MIN_K <= input_state.temperature_k <= T_MAX_K:
        raise PropertyContractError("TEMPERATURE_OUTSIDE_GAS_PROPERTY_CONTRACT")
    if not P_MIN_PA <= input_state.pressure_pa <= P_MAX_PA:
        raise PropertyContractError("PRESSURE_OUTSIDE_GAS_PROPERTY_CONTRACT")
    mass_fractions = _normalise_mass_fractions(input_state.mass_fractions)
    mole_fractions = _mole_fractions(mass_fractions)
    phase_screen = _phase_screen(input_state.temperature_k, input_state.pressure_pa, mole_fractions)
    cp_species = {"NH3": _shomate_cp_mass_nh3(input_state.temperature_k), "air": _air_cp0_mass(input_state.temperature_k)}
    h_species = {"NH3": _shomate_h_mass_nh3(input_state.temperature_k), "air": _air_h_increment_mass(input_state.temperature_k)}
    gas_constant = math.fsum(mass_fractions[name] * R_SPECIFIC[name] for name in SPECIES)
    cp = math.fsum(mass_fractions[name] * cp_species[name] for name in SPECIES)
    cv = cp - gas_constant
    if not math.isfinite(cp) or not math.isfinite(cv) or cv <= 0.0:
        raise PropertyContractError("NONPOSITIVE_MIXTURE_HEAT_CAPACITY")
    enthalpy = math.fsum(mass_fractions[name] * h_species[name] for name in SPECIES)
    internal = enthalpy - gas_constant * (input_state.temperature_k - T_REFERENCE_K)
    density = input_state.pressure_pa / (gas_constant * input_state.temperature_k)
    return GasOnlyProperties(
        temperature_k=input_state.temperature_k, pressure_pa=input_state.pressure_pa, mass_fractions=mass_fractions,
        mole_fractions=mole_fractions, molar_mass_kg_mol=1.0 / math.fsum(mass_fractions[name] / MOLAR_MASS[name] for name in SPECIES),
        gas_constant_j_kg_k=gas_constant, density_kg_m3=density, cp_j_kg_k=cp, cv_j_kg_k=cv,
        enthalpy_increment_j_kg_from_298_15_k=enthalpy, internal_energy_increment_j_kg_from_298_15_k=internal,
        declared_energy_reference="h_i(298.15 K)=0 per species; u_mix=h_mix-R_mix*(T-298.15 K)", phase_screen=phase_screen,
    )
