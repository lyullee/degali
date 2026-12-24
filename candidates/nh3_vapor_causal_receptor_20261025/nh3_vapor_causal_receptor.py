"""Fail-closed, vapor-only causal NH3 source-to-receptor candidate.

This candidate composes, but does not alter, three existing research paths:

* ``CausalNativeSource``: finite-clock native dense-blanket source state;
* ``IntervalCharacteristicNativePSS``: local native-PSS state propagated by
  its profile characteristic, ``dt/dx = L/q``; and
* the legacy NH3 + dry-air + water thermodynamic convention.

It deliberately does *not* add a Gaussian, ballistic, aerosol, evaporation,
or water-substitution transport kernel.  A packet is sealed only from source
history known at its interval end; receptor sampling is restricted to the
current source clock.  Thus a later source revision cannot re-create an
already reported concentration at an earlier clock by changing global
``ALEPH``/``RMAX`` or a whole-event profile.

The output is a candidate comparison basis, not a dense-gas concentration or
detector qualification.  See ``SCOPE.md`` for retained and excluded physics.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import math
import os
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
DEFAULT_REPOSITORY = Path(
    r"C:\Users\lyul\Desktop\CodexProjects\DEGALI_LH2_확산모델\repository"
)
REPOSITORY = Path(os.environ.get("DEGALI_REPOSITORY_ROOT", DEFAULT_REPOSITORY))
DEFAULT_STUDY = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
STUDY = Path(os.environ.get("RESS_STUDY_ROOT", DEFAULT_STUDY))
CAUSAL_CANDIDATE = STUDY / "results" / "ress_revision_20261023" / "causal_native_source_candidate"
BASE_PACKET = REPOSITORY / "candidates" / "time_local_observer_20261025" / "v40_local_packet_native_pss"
for entry in (CAUSAL_CANDIDATE / "degadisx_pkg", CAUSAL_CANDIDATE, BASE_PACKET):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from interval_characteristic_transport import IntervalCharacteristicNativePSS
from nh3_phase_contract import NH3PhaseHandoff, UnsupportedNH3Phase


LEGACY_ENTHALPY_REFERENCE = "legacy_ambient_mixture_J_per_kg"
LEGACY_DENSITY_REFERENCE = "legacy_contaminant_gas_source_state"


class NH3VaporScopeError(RuntimeError):
    """Raised before an unsupported phase or energy state reaches PSS."""


@dataclass(frozen=True)
class NH3VaporScope:
    """Declared scope of one resolved source-plane input.

    ``phase`` is an explicit phase ledger.  It must represent gas NH3 only;
    captured or airborne liquid is not sent to PSS.  Source-table ``fracv``
    is checked separately for every requested prefix because it is the legacy
    liquid-mass-fraction column.
    """

    phase: NH3PhaseHandoff
    enthalpy_reference: str = LEGACY_ENTHALPY_REFERENCE
    density_reference: str = LEGACY_DENSITY_REFERENCE

    def validate_declaration(self) -> dict:
        try:
            verdict = self.phase.assess_legacy_pss()
        except UnsupportedNH3Phase as exc:
            raise NH3VaporScopeError(str(exc)) from exc
        if self.phase.captured_liquid_nh3_kg > 0.0:
            raise NH3VaporScopeError(
                "WITHHELD_CAPTURED_LIQUID_NH3: a separate pool/evaporation "
                "handoff is required; captured liquid is not discarded or passed to PSS"
            )
        if self.enthalpy_reference != LEGACY_ENTHALPY_REFERENCE:
            raise NH3VaporScopeError(
                "WITHHELD_ENTHALPY_REFERENCE_TRANSFORM_REQUIRED: expected "
                f"{LEGACY_ENTHALPY_REFERENCE}"
            )
        if self.density_reference != LEGACY_DENSITY_REFERENCE:
            raise NH3VaporScopeError(
                "WITHHELD_DENSITY_REFERENCE_TRANSFORM_REQUIRED: expected "
                f"{LEGACY_DENSITY_REFERENCE}"
            )
        if verdict["status"] != "GAS_ONLY_INPUT_CONTRACT_MET_NOT_VALIDATED":
            raise NH3VaporScopeError(verdict["status"])
        return verdict


class VaporNH3CausalReceptor(IntervalCharacteristicNativePSS):
    """Vapor-only source/PSS composition with prefix-causal receptor reads."""

    def __init__(self, case, *, er1, scope: NH3VaporScope,
                 source_step_s: float = 0.1, pss_distance_step_m: float = 0.25,
                 interpolation: str = "linear"):
        self.scope = scope
        self.phase_verdict = scope.validate_declaration()
        self._validate_case_identity(case)
        self._energy_handoffs: list[dict] = []
        self._packet_energy: dict[int, dict] = {}
        super().__init__(case, er1=er1, source_step_s=source_step_s,
                         pss_distance_step_m=pss_distance_step_m)
        # The inherited class defaults to CausalNativeSource's linear source
        # convention.  An alternate causal hold convention is permitted only
        # when asked for explicitly; it still never reads a future sample.
        if interpolation != "linear":
            from causal_native_source import CausalNativeSource
            self.source = CausalNativeSource(
                case, er1=er1, max_step_s=source_step_s,
                interpolation=interpolation,
            )
            self.packets.clear()
            self._handoff_index = 0
        self.interpolation = interpolation

    @staticmethod
    def _validate_case_identity(case) -> None:
        if str(case.gas.name).strip().upper() not in {"NH3", "AMMONIA"}:
            raise NH3VaporScopeError("WITHHELD_NON_NH3_CASE")
        humidity = float(case.ambient.humid)
        if not math.isfinite(humidity) or humidity < 0.0:
            raise NH3VaporScopeError("WITHHELD_INVALID_AMBIENT_HUMIDITY")
        source = case.source
        for name in ("time", "rate", "wc", "temp", "fracv", "enthalpy", "rho"):
            value = np.asarray(getattr(source, name), dtype=float)
            if value.ndim != 1 or not np.all(np.isfinite(value)):
                raise NH3VaporScopeError(f"WITHHELD_INVALID_SOURCE_{name.upper()}")

    def _validate_vapor_prefix(self, clock_s: float) -> None:
        """Validate only source information available by this source clock."""
        source = self.case.source
        knots = np.asarray(source.time, dtype=float)
        times = np.unique(np.concatenate([knots[knots <= clock_s], [clock_s]]))
        rate = np.interp(times, knots, np.asarray(source.rate, dtype=float))
        wc = np.interp(times, knots, np.asarray(source.wc, dtype=float))
        fracv = np.interp(times, knots, np.asarray(source.fracv, dtype=float))
        temp = np.interp(times, knots, np.asarray(source.temp, dtype=float))
        enth = np.interp(times, knots, np.asarray(source.enthalpy, dtype=float))
        rho = np.interp(times, knots, np.asarray(source.rho, dtype=float))
        active = rate > 0.0
        if np.any(active & (np.abs(fracv) > 1.0e-12)):
            raise NH3VaporScopeError(
                "UNSUPPORTED_AIRBORNE_LIQUID_NH3: source fracv is nonzero in the requested prefix"
            )
        if np.any(active & ((wc <= 0.0) | (wc > 1.0))):
            raise NH3VaporScopeError("WITHHELD_INVALID_NH3_GAS_MASS_FRACTION")
        if np.any(active & ((temp <= 0.0) | (rho <= 0.0))):
            raise NH3VaporScopeError("WITHHELD_INVALID_GAS_SOURCE_STATE")
        if not np.all(np.isfinite(enth)):
            raise NH3VaporScopeError("WITHHELD_INVALID_LEGACY_ENTHALPY")
        # This is the exact legacy source convention in IO.FOR/CausalNativeSource:
        # dry air is (1-wc)/(1+ambient humidity); the non-negative remainder
        # is the water constituent.  No NH3 liquid is folded into water.
        wa = (1.0 - wc) / (1.0 + float(self.case.ambient.humid))
        water = 1.0 - wc - wa
        if np.any(active & ((wa < 0.0) | (water < -1.0e-12))):
            raise NH3VaporScopeError("WITHHELD_INVALID_LEGACY_AIR_WATER_COMPOSITION")

    def advance_to(self, clock_s: float):
        self._validate_vapor_prefix(float(clock_s))
        before_handoff = self._handoff_index
        before_packet = len(self.packets)
        snapshot = super().advance_to(clock_s)
        new_handoffs = self.source.handoffs[before_handoff:self._handoff_index]
        packets_by_time = {packet.t0_s: index for index, packet in enumerate(self.packets[before_packet:], before_packet)}
        for hand in new_handoffs:
            mixture_mass = float(hand.get("interval_out_mixture_kg", 0.0))
            energy = float(hand.get("interval_out_enthalpy_J", 0.0))
            specific = hand.get("reference_enthalpy_J_kg")
            if specific is None:
                # No spatial source state means no receptor calculation.  Keep
                # it as an explicit, non-spatial energy allocation instead.
                self._energy_handoffs.append({
                    "time_s": float(hand["time_s"]), "status": "WITHHELD_NO_SPATIAL_HANDOFF",
                    "mixture_mass_kg": mixture_mass, "energy_J": energy,
                })
                continue
            if mixture_mass <= 0.0:
                raise NH3VaporScopeError("WITHHELD_NONPOSITIVE_MIXTURE_MASS_FOR_ENERGY_HANDOFF")
            interval_specific = energy / mixture_mass
            endpoint_specific = float(specific)
            record = {
                "time_s": float(hand["time_s"]), "status": "SPATIAL_PACKET_HANDOFF",
                "mixture_mass_kg": mixture_mass, "energy_J": energy,
                "interval_specific_enthalpy_J_kg": interval_specific,
                "endpoint_specific_enthalpy_J_kg": endpoint_specific,
                "endpoint_vs_interval_energy_difference_J": energy - mixture_mass * endpoint_specific,
                "energy_residual_J": energy - mixture_mass * interval_specific,
            }
            self._energy_handoffs.append(record)
            index = packets_by_time.get(float(hand["time_s"]))
            if index is None:
                raise NH3VaporScopeError("WITHHELD_MISSING_SPATIAL_PACKET_FOR_ENERGY_HANDOFF")
            old = self.packets[index]
            # Source quantities are integrated across a finite interval.  Use
            # E_interval/M_interval, not the interval endpoint value, to seed
            # PSS.  This changes no mass or energy and leaves the endpoint
            # mismatch visible in the audit instead of rescaling C(x,t).
            packet = replace(old, enthalpy_j_kg=interval_specific)
            endpoint_rate = self._endpoint_rate.pop(id(old))
            self._endpoint_rate[id(packet)] = endpoint_rate
            self._packet_energy[id(packet)] = record
            self.packets[index] = packet
        return snapshot

    def sample_now(self, *, distance_m: float) -> dict:
        """Return only the current online-clock receptor state.

        Historical replay after a later source refresh is intentionally not an
        online causal output.  The inherited transport clock uses only sealed
        interval packets, each derived from source history available at its
        own interval end, and never consults a global event radius or ALEPH.
        """
        if not self.refreshes:
            raise RuntimeError("advance_to must be called before sample_now")
        now = self.refreshes[-1]
        result = super().sensor(distance_m=distance_m, time_s=now)
        return result | {
            "online_source_clock_s": now,
            "source_history_cutoff_s": now,
            "phase_scope": "NH3 vapour + dry air + water only",
            "enthalpy_reference": LEGACY_ENTHALPY_REFERENCE,
            "global_ALEPH_used": False,
            "global_RMAX_used": False,
        }

    def audit(self) -> dict:
        source = self.source.snapshot()
        closure = self.closure()
        energy = self._energy_handoffs
        source_out = float(source["ledger"]["out_enthalpy"])
        allocated = float(sum(item["energy_J"] for item in energy))
        spatial_residuals = [abs(item["energy_residual_J"]) for item in energy
                             if item["status"] == "SPATIAL_PACKET_HANDOFF"]
        endpoint_differences = [abs(item["endpoint_vs_interval_energy_difference_J"])
                                for item in energy if item["status"] == "SPATIAL_PACKET_HANDOFF"]
        return {
            "status": "VAPOR_NH3_CAUSAL_SOURCE_TO_LOCAL_PSS_CANDIDATE_NOT_VALIDATED",
            "phase_contract": self.phase_verdict,
            "source_out_NH3_kg": closure["source_out_NH3_kg"],
            "allocated_packet_NH3_kg": closure["packet_allocated_NH3_kg"],
            "NH3_allocation_residual_kg": closure["allocation_residual_kg"],
            "source_out_enthalpy_J": source_out,
            "handoff_allocated_enthalpy_J": allocated,
            "handoff_energy_allocation_residual_J": source_out - allocated,
            "max_interval_handoff_energy_residual_J": max(spatial_residuals, default=0.0),
            "max_endpoint_vs_interval_energy_difference_J": max(endpoint_differences, default=0.0),
            "source_balance_residual": np.asarray(source["balance_residual"], dtype=float).tolist(),
            "future_source_queries": source["future_queries"],
            "global_ALEPH_used": False,
            "global_RMAX_used": False,
            "dense_gas_field_validated": False,
            "detector_qualified": False,
            "aerosol_chain_completed": False,
            "transport_limit": "local native PSS state/characteristic only; no full transient dense-cloud field",
        }
