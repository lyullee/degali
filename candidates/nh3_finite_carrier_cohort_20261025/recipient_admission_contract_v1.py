"""Conservative admission gate between a finite-carrier packet and a plume solver.

This module deliberately does *not* call DEGADIS or a jet model. It rejects a
packet that cannot preserve handoff location, clock, momentum geometry, and
thermodynamic reference. Passing is not a receiver calculation or validation.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any


class RecipientAdmissionError(ValueError):
    """Raised for malformed declarations; none are repaired implicitly."""


@dataclass(frozen=True)
class RecipientInterfaceProfile:
    receiver_id: str
    accepts_absolute_clock: bool
    accepts_dry_air_mass: bool
    accepts_all_gas_only: bool
    accepts_vector_momentum: bool
    accepts_geometry_moments: bool
    phase_reference_id: str | None
    legacy_humidity_basis: bool = False


def _finite(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def _vector3(value: Any) -> bool:
    return isinstance(value, (list, tuple)) and len(value) == 3 and all(_finite(v) for v in value)


def _close(a: float, b: float, *, rtol: float = 1e-9) -> bool:
    return abs(a - b) <= rtol * max(abs(a), abs(b), 1.0)


def _withheld(reason: str, *, packet: dict[str, Any], missing: list[str] | None = None) -> dict[str, Any]:
    return {"status": reason, "recipient_admitted": False, "recipient_qualified": False,
            "physical_validation": False, "missing_or_incompatible": missing or [],
            "packet_schema": packet.get("schema"),
            "scope": "Admission/conservation gate only; no recipient execution or validation."}


def admit_finite_carrier_packet(*, packet: dict[str, Any], declared_handoff: dict[str, Any],
                                receiver: RecipientInterfaceProfile) -> dict[str, Any]:
    """Check a no-reinterpretation handoff before any spatial recipient call.

    ``declared_handoff`` is separate from the v3 accounting packet because the
    v3 schema has no spatial/momentum state. An adapter must supply every field
    from an independently auditable trajectory; it must not invent ground-source
    defaults at this boundary.
    """
    if not isinstance(packet, dict) or not isinstance(declared_handoff, dict):
        raise RecipientAdmissionError("packet and handoff declarations must be mappings")
    if not packet.get("status", "").startswith("UNQUALIFIED_ENERGY_CLOSED"):
        return _withheld("WITHHELD_PACKET_NOT_ENERGY_CLOSED", packet=packet)
    needed_packet = ("recipient_nh3_gas_mass_kg", "recipient_residual_liquid_nh3_mass_kg",
                     "recipient_dry_air_mass_kg", "recipient_phase_reference_enthalpy_J",
                     "evaluation_time_s", "source_kinetic_energy_J_pending_resolution")
    needed_handoff = ("handoff_time_s", "position_m", "velocity_m_s", "momentum_kg_m_s",
                      "projected_area_m2", "horizontal_second_moment_m2", "vertical_second_moment_m2",
                      "phase_reference_id", "water_mass_kg", "receiver_nh3_gas_mass_kg",
                      "receiver_dry_air_mass_kg", "receiver_phase_reference_enthalpy_J",
                      "kinetic_energy_resolution", "coordinate_reference")
    missing = [k for k in needed_packet if k not in packet] + [k for k in needed_handoff if k not in declared_handoff]
    if missing:
        return _withheld("WITHHELD_SPATIAL_MOMENTUM_OR_REFERENCE_LEDGER_MISSING", packet=packet, missing=missing)
    scalar_packet = needed_packet
    scalar_handoff = ("handoff_time_s", "projected_area_m2", "horizontal_second_moment_m2",
                      "vertical_second_moment_m2", "water_mass_kg", "receiver_nh3_gas_mass_kg",
                      "receiver_dry_air_mass_kg", "receiver_phase_reference_enthalpy_J")
    if (not all(_finite(packet[k]) for k in scalar_packet)
            or not all(_finite(declared_handoff[k]) for k in scalar_handoff)
            or not _vector3(declared_handoff["position_m"])
            or not _vector3(declared_handoff["velocity_m_s"])
            or not _vector3(declared_handoff["momentum_kg_m_s"])):
        return _withheld("WITHHELD_NONFINITE_SPATIAL_MOMENTUM_OR_THERMAL_DECLARATION", packet=packet)
    if packet["recipient_residual_liquid_nh3_mass_kg"] != 0.0:
        return _withheld("WITHHELD_TWO_PHASE_RECIPIENT", packet=packet)
    if declared_handoff["water_mass_kg"] != 0.0 or receiver.legacy_humidity_basis:
        return _withheld("WITHHELD_WET_OR_LEGACY_HUMIDITY_REFERENCE", packet=packet)
    if (declared_handoff["projected_area_m2"] <= 0.0 or declared_handoff["horizontal_second_moment_m2"] <= 0.0
            or declared_handoff["vertical_second_moment_m2"] <= 0.0 or not declared_handoff["coordinate_reference"]):
        return _withheld("WITHHELD_INVALID_SPATIAL_SUPPORT", packet=packet)
    if not _close(packet["evaluation_time_s"], declared_handoff["handoff_time_s"]):
        return _withheld("WITHHELD_CLOCK_ORIGIN_RESET_OR_POSTHANDOFF_EVOLUTION", packet=packet)
    if declared_handoff["phase_reference_id"] != receiver.phase_reference_id:
        return _withheld("WITHHELD_PHASE_REFERENCE_MISMATCH", packet=packet)
    if declared_handoff["kinetic_energy_resolution"] != "resolved_in_separate_trajectory_ledger":
        return _withheld("WITHHELD_UNRESOLVED_KINETIC_ENERGY", packet=packet)
    if not all((receiver.accepts_absolute_clock, receiver.accepts_dry_air_mass,
                receiver.accepts_all_gas_only, receiver.accepts_vector_momentum,
                receiver.accepts_geometry_moments)):
        return _withheld("WITHHELD_RECIPIENT_CAPABILITY_MISMATCH", packet=packet)
    checks = {
        "nh3_gas_mass_conserved": _close(packet["recipient_nh3_gas_mass_kg"], declared_handoff["receiver_nh3_gas_mass_kg"]),
        "dry_air_mass_conserved_once": _close(packet["recipient_dry_air_mass_kg"], declared_handoff["receiver_dry_air_mass_kg"]),
        "phase_reference_enthalpy_conserved_once": _close(packet["recipient_phase_reference_enthalpy_J"], declared_handoff["receiver_phase_reference_enthalpy_J"]),
        "absolute_handoff_clock_preserved": _close(packet["evaluation_time_s"], declared_handoff["handoff_time_s"]),
        "water_not_added": declared_handoff["water_mass_kg"] == 0.0,
    }
    if not all(checks.values()):
        return _withheld("WITHHELD_RECIPIENT_CONSERVATION_CONTROL_FAILURE", packet=packet,
                         missing=[k for k, ok in checks.items() if not ok])
    return {"status": "UNQUALIFIED_RECIPIENT_ADMISSION_READY_FOR_SEPARATE_ADAPTER_AUDIT",
            "recipient_admitted": True, "recipient_qualified": False, "physical_validation": False,
            "conservation_controls": checks, "coordinate_reference": declared_handoff["coordinate_reference"],
            "scope": "All-gas dry admission only; no plume execution, wet chemistry, condensation, rainout, or validation."}
