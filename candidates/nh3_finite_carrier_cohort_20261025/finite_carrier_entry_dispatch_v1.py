"""Energy-checked dispatch between subcooled and exactly saturated NH3 entries.

This is an entry admission gate, not a source-to-plume adapter.  It refuses to
raise a subcooled liquid to saturation or discard a primary-vapour energy
ledger merely to use the simpler saturated-entry reference.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

from CoolProp.CoolProp import PropsSI

from finite_carrier_dry_nh3_air import FiniteCarrierDryNH3Drop, FiniteCarrierScopeError
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference, SaturatedEntryScopeError


NH3 = "Ammonia"


@dataclass(frozen=True)
class FiniteCarrierEntry:
    pressure_Pa: float
    liquid_temperature_K: float
    liquid_specific_enthalpy_J_kg: float
    diameter_m: float
    dry_air_mass_kg: float
    carrier_gas_temperature_K: float
    primary_vapour_nh3_mass_kg: float = 0.0
    primary_vapour_enthalpy_J: float = 0.0


def _finite(values) -> bool:
    return all(math.isfinite(float(v)) for v in values)


def _close(a: float, b: float, *, rtol: float = 1e-8) -> bool:
    return abs(a-b) <= rtol * max(abs(a), abs(b), 1.0)


def _withheld(reason: str, **details: Any) -> dict[str, Any]:
    return {"status": reason, "route": None, "recipient_qualified": False,
            "physical_validation": False, "details": details,
            "scope": "Entry dispatch only; no source partition, spatial handoff, recipient, or validation."}


def dispatch_finite_carrier_entry(entry: FiniteCarrierEntry, *, near_saturation_pressure_Pa: float = 100.0,
                                  temperature_tolerance_K: float = 1e-8,
                                  enthalpy_relative_tolerance: float = 1e-8) -> dict[str, Any]:
    """Admit only a source state matching one route's conserved entry ledger.

    Saturated entry preserves an explicit primary-vapour energy ledger.  The
    current subcooled model supports primary-vapour mass **only** when no
    source-primary energy needs to be mapped; therefore a nonzero primary
    ledger is retained as a withheld incompatibility, never zeroed.
    """
    values = (entry.pressure_Pa, entry.liquid_temperature_K, entry.liquid_specific_enthalpy_J_kg,
              entry.diameter_m, entry.dry_air_mass_kg, entry.carrier_gas_temperature_K,
              entry.primary_vapour_nh3_mass_kg, entry.primary_vapour_enthalpy_J,
              near_saturation_pressure_Pa, temperature_tolerance_K, enthalpy_relative_tolerance)
    if (not _finite(values) or entry.pressure_Pa <= 0 or entry.diameter_m <= 0 or entry.dry_air_mass_kg <= 0
            or entry.primary_vapour_nh3_mass_kg < 0 or near_saturation_pressure_Pa <= 0
            or temperature_tolerance_K < 0 or enthalpy_relative_tolerance <= 0):
        return _withheld("WITHHELD_ENTRY_INPUT_RANGE")
    tsat = float(PropsSI("T", "P", entry.pressure_Pa, "Q", 0, NH3))
    hsat = float(PropsSI("Hmass", "P", entry.pressure_Pa, "Q", 0, NH3))
    psat = float(PropsSI("P", "T", entry.liquid_temperature_K, "Q", 0, NH3))
    subcooling_pressure = entry.pressure_Pa - psat
    saturated = abs(entry.liquid_temperature_K-tsat) <= temperature_tolerance_K
    if saturated:
        if not _close(entry.liquid_specific_enthalpy_J_kg, hsat, rtol=enthalpy_relative_tolerance):
            return _withheld("WITHHELD_SATURATED_SOURCE_ENTHALPY_REFERENCE_MISMATCH", source_h=entry.liquid_specific_enthalpy_J_kg, saturated_h=hsat)
        try:
            model = SaturatedEntryFiniteCarrierReference(
                pressure_Pa=entry.pressure_Pa, diameter_m=entry.diameter_m, dry_air_mass_kg=entry.dry_air_mass_kg,
                gas_temperature_K=entry.carrier_gas_temperature_K,
                initial_primary_vapour_nh3_mass_kg=entry.primary_vapour_nh3_mass_kg,
                initial_primary_vapour_enthalpy_J=entry.primary_vapour_enthalpy_J)
        except SaturatedEntryScopeError as exc:
            return _withheld("WITHHELD_SATURATED_ENTRY_SCOPE", error=str(exc))
        return {"status": "UNQUALIFIED_SATURATED_ENTRY_ADMITTED", "route": "exact_saturated_entry",
                "model": model, "tsat_K": tsat, "source_subcooling_pressure_Pa": subcooling_pressure,
                "liquid_enthalpy_residual_J_kg": entry.liquid_specific_enthalpy_J_kg-hsat,
                "primary_vapour_energy_preserved": True, "recipient_qualified": False,
                "physical_validation": False}
    if subcooling_pressure <= near_saturation_pressure_Pa:
        return _withheld("WITHHELD_NEAR_SATURATION_ENTRY_REQUIRES_COUPLED_FLASH", tsat_K=tsat,
                         source_subcooling_pressure_Pa=subcooling_pressure)
    if entry.primary_vapour_nh3_mass_kg != 0.0 or entry.primary_vapour_enthalpy_J != 0.0:
        return _withheld("WITHHELD_SUBCOOLED_PRIMARY_VAPOUR_ENERGY_REFERENCE_UNMAPPED",
                         primary_vapour_nh3_mass_kg=entry.primary_vapour_nh3_mass_kg,
                         primary_vapour_enthalpy_J=entry.primary_vapour_enthalpy_J)
    try:
        model = FiniteCarrierDryNH3Drop(liquid_temperature_K=entry.liquid_temperature_K,
                                        diameter_m=entry.diameter_m, dry_air_mass_kg=entry.dry_air_mass_kg,
                                        gas_temperature_K=entry.carrier_gas_temperature_K,
                                        pressure_Pa=entry.pressure_Pa, initial_vapour_nh3_mass_kg=0.0,
                                        minimum_subcooling_pressure_Pa=near_saturation_pressure_Pa)
    except FiniteCarrierScopeError as exc:
        return _withheld("WITHHELD_SUBCOOLED_ENTRY_SCOPE", error=str(exc))
    reference_h = model.interface(entry.liquid_temperature_K).liquid_enthalpy_J_kg
    if not _close(entry.liquid_specific_enthalpy_J_kg, reference_h, rtol=enthalpy_relative_tolerance):
        return _withheld("WITHHELD_SUBCOOLED_SOURCE_ENTHALPY_REFERENCE_MISMATCH", source_h=entry.liquid_specific_enthalpy_J_kg,
                         subcooled_reference_h=reference_h, source_subcooling_pressure_Pa=subcooling_pressure)
    return {"status": "UNQUALIFIED_SUBCOOLED_DRY_ENTRY_ADMITTED", "route": "subcooled_dry_nh3_air",
            "model": model, "tsat_K": tsat, "source_subcooling_pressure_Pa": subcooling_pressure,
            "liquid_enthalpy_residual_J_kg": entry.liquid_specific_enthalpy_J_kg-reference_h,
            "primary_vapour_energy_preserved": True, "recipient_qualified": False,
            "physical_validation": False}
