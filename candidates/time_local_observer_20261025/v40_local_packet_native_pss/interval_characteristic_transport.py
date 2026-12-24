"""Interval-flux-consistent local packet experiment built on v40 native PSS.

This is intentionally a separate candidate from ``local_packet_transport``.
It does not alter the archived v40 result.  The source ledger exports a mass
integrated over ``[t_end-dt,t_end]``; therefore PSS receives ``qbar=m/dt``,
not the endpoint source rate.  A packet travels at the native PSS-profile
characteristic speed ``U=qbar/L(x)``, where ``L`` is the native cross-section
integral of contaminant concentration.  Consequently a finite interval has
local support length ``U(x)*dt`` and ``L*U*dt=m`` without scaling a
concentration field.

This is a conservation/kinematics hypothesis.  It is not a native transient
parity implementation and is not promoted for validation or detector use.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import replace
import math

import numpy as np

from local_packet_transport import LocalPacket, LocalPacketNativePSS
from degadisx.core.constants import SQRTPI
from degadisx.core.downwind import P_BEFF, P_DH, P_RHOUH, P_SY2
from degadisx.core.numerics import gamma


class IntervalCharacteristicNativePSS(LocalPacketNativePSS):
    """v40 PSS state with interval flux and profile-characteristic clocks."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._endpoint_rate: dict[int, float] = {}
        self._path_cache: dict[tuple[int, float], dict] = {}

    def advance_to(self, clock_s: float):
        before = len(self.packets)
        result = super().advance_to(clock_s)
        for index in range(before, len(self.packets)):
            endpoint_packet = self.packets[index]
            qbar = endpoint_packet.nh3_mass_kg / endpoint_packet.dt_s
            if not math.isfinite(qbar) or qbar <= 0.0:
                raise RuntimeError("nonpositive interval NH3 flux")
            if not math.isfinite(endpoint_packet.line_inventory_kg_m) or endpoint_packet.line_inventory_kg_m <= 0.0:
                raise RuntimeError("packet lacks a positive source profile line inventory")
            # velocity at x=0 is only a diagnostic seed.  Receptor timing is
            # obtained from _path(), not from ballistic u0*x.
            packet = replace(
                endpoint_packet,
                source_rate_kg_s=qbar,
                velocity_m_s=qbar / endpoint_packet.line_inventory_kg_m,
            )
            self._endpoint_rate[id(packet)] = endpoint_packet.source_rate_kg_s
            self.packets[index] = packet
        return result

    @staticmethod
    def _line(state, y, a1: float, gammaf: float) -> float:
        return float(
            2.0 * state.cc * state.sz * gammaf / a1
            * (state.bb + SQRTPI / 2.0 * math.sqrt(max(y[P_SY2], 0.0)))
        )

    def _path(self, packet: LocalPacket, distance_m: float) -> dict:
        """Integrate native PSS and the characteristic time in one x march."""
        if distance_m < 0.0:
            raise ValueError("distance must be nonnegative")
        key = (id(packet), float(distance_m))
        cached = self._path_cache.get(key)
        if cached is not None:
            return cached
        qbar = packet.source_rate_kg_s
        dw = self._downwind(packet)
        a1 = dw.alpha1
        y = np.zeros(4)
        y[P_RHOUH] = packet.density_kg_m3 * dw.consts.ueff0 * (packet.sz_m / self.case.z0) ** a1
        y[P_SY2] = 0.0
        y[P_BEFF] = packet.half_width_m
        y[P_DH] = 0.0
        dw.sz_seed = packet.sz_m
        n = max(1, int(math.ceil(distance_m / self.pss_distance_step_m))) if distance_m else 0
        x = 0.0
        tau = 0.0
        state = None
        for _ in range(n):
            d1 = np.zeros(4)
            state0 = dw.pss(x, y, d1, qbar)
            line0 = self._line(state0, y, a1, dw.gammaf)
            dx = distance_m / n
            midpoint = y + 0.5 * dx * d1
            if not np.all(np.isfinite(midpoint)) or midpoint[P_BEFF] <= 0.0:
                raise RuntimeError("nonphysical local PSS midpoint")
            d2 = np.zeros(4)
            dw.pss(x + 0.5 * dx, midpoint, d2, qbar)
            y += dx * d2
            if not np.all(np.isfinite(y)) or y[P_BEFF] <= 0.0:
                raise RuntimeError("nonphysical local PSS state")
            x += dx
            dend = np.zeros(4)
            state = dw.pss(x, y, dend, qbar)
            line1 = self._line(state, y, a1, dw.gammaf)
            if min(line0, line1) <= 0.0 or not math.isfinite(line0 + line1):
                raise RuntimeError("nonpositive native PSS profile inventory")
            # dt/dx = L/q follows from native profile flux q = L*U.
            tau += 0.5 * dx * (line0 + line1) / qbar
        if state is None:
            derivative = np.zeros(4)
            state = dw.pss(0.0, y, derivative, qbar)
        line = self._line(state, y, a1, dw.gammaf)
        if line <= 0.0 or not math.isfinite(line):
            raise RuntimeError("nonpositive native PSS final profile inventory")
        speed = qbar / line
        result = {
            "distance_m": float(distance_m), "cc_kg_m3": float(state.cc),
            "line_inventory_kg_m": float(line), "travel_time_s": float(tau),
            "characteristic_speed_m_s": float(speed),
            "support_length_m": float(speed * packet.dt_s),
            "native_profile_flux_kg_s": float(line * speed),
            "native_profile_flux_residual_kg_s": float(line * speed - qbar),
        }
        self._path_cache[key] = result
        return result

    def interval_rate_diagnostic(self) -> dict:
        records = []
        for packet in self.packets:
            endpoint = self._endpoint_rate[id(packet)]
            qbar = packet.source_rate_kg_s
            records.append({
                "t_end_s": packet.t0_s, "interval_s": packet.dt_s,
                "interval_rate_kg_s": qbar, "endpoint_rate_kg_s": endpoint,
                "difference_kg_s": qbar - endpoint,
                "relative_difference": (qbar - endpoint) / endpoint if endpoint else None,
            })
        diffs = np.asarray([r["relative_difference"] for r in records if r["relative_difference"] is not None], float)
        return {
            "definition": "qbar=interval_out_NH3_kg/interval_s; endpoint rate retained only as a diagnostic",
            "packet_count": len(records),
            "max_abs_relative_difference": float(np.max(abs(diffs))) if len(diffs) else None,
            "rms_relative_difference": float(np.sqrt(np.mean(diffs * diffs))) if len(diffs) else None,
            "records": records,
        }

    def packet_mass_consistency(self, packet: LocalPacket, *, distance_m: float) -> dict:
        path = self._path(packet, distance_m)
        qbar = packet.source_rate_kg_s
        source_speed = qbar / packet.line_inventory_kg_m
        source_length = source_speed * packet.dt_s
        source_mass = packet.line_inventory_kg_m * source_length
        pss_mass = path["line_inventory_kg_m"] * path["support_length_m"]
        return {
            "distance_m": distance_m, "packet_NH3_mass_kg": packet.nh3_mass_kg,
            "interval_rate_kg_s": qbar,
            "endpoint_rate_kg_s": self._endpoint_rate[id(packet)],
            "source_line_inventory_kg_m": packet.line_inventory_kg_m,
            "source_characteristic_speed_m_s": source_speed,
            "source_support_length_m": source_length,
            "source_profile_mass_kg": source_mass,
            "source_profile_residual_kg": source_mass - packet.nh3_mass_kg,
            "pss_line_inventory_kg_m": path["line_inventory_kg_m"],
            "pss_characteristic_speed_m_s": path["characteristic_speed_m_s"],
            "pss_support_length_m": path["support_length_m"],
            "pss_profile_mass_kg": pss_mass,
            "pss_profile_residual_kg": pss_mass - packet.nh3_mass_kg,
            "travel_time_s": path["travel_time_s"],
            "native_profile_flux_kg_s": path["native_profile_flux_kg_s"],
            "native_profile_flux_residual_kg_s": path["native_profile_flux_residual_kg_s"],
        }

    def _arrival_span(self, packet: LocalPacket, distance_m: float) -> tuple[float, float, dict]:
        path = self._path(packet, distance_m)
        # t0 is source interval end; no centring shift or future source query.
        return packet.t0_s - packet.dt_s + path["travel_time_s"], packet.t0_s + path["travel_time_s"], path

    def support_coverage(self, *, distance_m: float, start_s: float, end_s: float) -> dict:
        spans = []
        for packet in self.packets:
            lo, hi, _ = self._arrival_span(packet, distance_m)
            lo, hi = max(lo, start_s), min(hi, end_s)
            if hi > lo:
                spans.append((lo, hi))
        spans.sort(); merged = []
        for lo, hi in spans:
            if not merged or lo > merged[-1][1]:
                merged.append([lo, hi])
            else:
                merged[-1][1] = max(merged[-1][1], hi)
        covered = sum(hi-lo for lo, hi in merged)
        gaps, cursor = [], start_s
        for lo, hi in merged:
            if lo > cursor: gaps.append([cursor, lo])
            cursor = max(cursor, hi)
        if cursor < end_s: gaps.append([cursor, end_s])
        return {"window_s": [start_s, end_s], "coverage_s": covered,
                "coverage_fraction": covered/(end_s-start_s), "gap_count": len(gaps),
                "max_gap_s": max((hi-lo for lo, hi in gaps), default=0.0), "gaps_s": gaps,
                "support_rule": "[interval_end-dt+tau(x), interval_end+tau(x))"}

    def sensor(self, *, distance_m: float, time_s: float) -> dict:
        active = []
        for packet in self.packets:
            lo, hi, path = self._arrival_span(packet, distance_m)
            if lo <= time_s < hi:
                active.append((packet, path))
        if not active:
            return {"status": "WITHHELD_NO_PACKET_AT_RECEPTOR", "time_s": time_s,
                    "distance_m": distance_m, "physical_zero": False,
                    "reason": "no interval-characteristic packet support intersects receptor"}
        return {
            "status": "COMPLETED_INTERVAL_CHARACTERISTIC_NATIVE_PSS_PACKET",
            "time_s": time_s, "distance_m": distance_m,
            "cc_kg_m3": float(sum(path["cc_kg_m3"] for _, path in active)),
            "active_packet_count": len(active),
            "active_packet_mass_kg": float(sum(packet.nh3_mass_kg for packet, _ in active)),
            "physical_zero": False, "global_ALEPH_used": False, "global_RMAX_used": False,
            "composition_conversion": "WITHHELD_PER_PACKET_MIXING_TABLE",
            "transport_clock": "native_PSS_profile_characteristic",
        }
