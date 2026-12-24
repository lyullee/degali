"""Fail-closed phase/enthalpy contract for legacy native PSS source input.

The native thermo is a contaminant + dry-air + water system.  It does not
transport a distinct liquid-NH3 phase.  This adapter intentionally performs
no flash, evaporation, liquid-to-water substitution, or enthalpy conversion.
It only states whether a caller supplied a gas-only source already expressed
in the legacy ambient-mixture enthalpy reference.
"""
from __future__ import annotations

from dataclasses import dataclass


class UnsupportedNH3Phase(RuntimeError):
    """Raised before a liquid-NH3 packet could be silently consumed as gas."""


@dataclass(frozen=True)
class NH3PhaseHandoff:
    vapor_nh3_kg: float
    airborne_liquid_nh3_kg: float
    captured_liquid_nh3_kg: float
    enthalpy_reference: str
    density_reference: str

    def assess_legacy_pss(self) -> dict:
        for name in ("vapor_nh3_kg", "airborne_liquid_nh3_kg", "captured_liquid_nh3_kg"):
            if getattr(self, name) < 0:
                raise ValueError(f"{name} must be nonnegative")
        base = {
            "thermo_capability": "contaminant_gas + dry_air + water(vapour/liquid); no liquid_NH3 phase",
            "automatic_transforms": "none",
            "captured_liquid_route": "separate pool/evaporation model required; not a PSS pass condition",
        }
        if self.airborne_liquid_nh3_kg > 0:
            raise UnsupportedNH3Phase(
                "UNSUPPORTED_AIRBORNE_LIQUID_NH3: legacy PSS cannot consume NH3 aerosol/liquid mass"
            )
        if self.vapor_nh3_kg <= 0:
            return base | {"status": "WITHHELD_NO_VAPOUR_NH3_FOR_LEGACY_PSS"}
        if self.enthalpy_reference != "legacy_ambient_mixture_J_per_kg":
            return base | {"status": "WITHHELD_ENTHALPY_REFERENCE_TRANSFORM_REQUIRED"}
        if self.density_reference != "legacy_contaminant_gas_source_state":
            return base | {"status": "WITHHELD_DENSITY_REFERENCE_TRANSFORM_REQUIRED"}
        return base | {"status": "GAS_ONLY_INPUT_CONTRACT_MET_NOT_VALIDATED"}
