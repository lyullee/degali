"""Local-clock packet experiment using native blanket handoffs and PSS closure.

This isolated candidate replaces only the transient observer kinematic
consumer.  Each source interval exports an immutable packet at its own clock;
the packet moves as ``x = u_packet * (t-t0)``.  No global ALEPH or RMAX enters
packet motion.  At a receptor crossing, native PSS material/entrainment
derivatives are integrated in the packet's travelled distance.

The finite packet support is a rectangular time bin of width ``u*dt``.  That
is an explicit numerical representation of the source interval, not a
Gaussian plume or an asserted validated concentration model.  It exists to
test refresh-grid invariance and source-to-packet mass allocation.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
SOURCE_CANDIDATE = STUDY / "results" / "ress_revision_20261023" / "causal_native_source_candidate"
for entry in (SOURCE_CANDIDATE, SOURCE_CANDIDATE / "degadisx_pkg"):
    if str(entry) not in sys.path:
        sys.path.insert(0, str(entry))

from causal_native_source import CausalNativeSource
from degadisx.core.constants import SQRTPI
from degadisx.core.downwind import Downwind, P_BEFF, P_DH, P_RHOUH, P_SY2
from degadisx.core.numerics import gamma


@dataclass(frozen=True)
class LocalPacket:
    t0_s: float
    dt_s: float
    nh3_mass_kg: float
    source_rate_kg_s: float
    velocity_m_s: float
    half_width_m: float
    sz_m: float
    cc_kg_m3: float
    density_kg_m3: float
    wc: float
    wa: float
    enthalpy_j_kg: float
    line_inventory_kg_m: float
    mode: str

    @property
    def support_length_m(self) -> float:
        return abs(self.velocity_m_s * self.dt_s)


class LocalPacketNativePSS:
    """Append-only source packet ledger and local PSS receptor evaluator."""

    def __init__(self, case, *, er1, source_step_s: float = 0.1, pss_distance_step_m: float = 0.25):
        if not (math.isfinite(pss_distance_step_m) and pss_distance_step_m > 0.0):
            raise ValueError("pss_distance_step_m must be positive")
        self.source = CausalNativeSource(case, er1=er1, max_step_s=source_step_s)
        self.case, self.er1 = case, er1
        self.pss_distance_step_m = float(pss_distance_step_m)
        self.packets: list[LocalPacket] = []
        self._handoff_index = 0
        self.refreshes: list[float] = []
        self.packet_failures: list[dict] = []

    def advance_to(self, clock_s: float):
        if self.refreshes and clock_s <= self.refreshes[-1]:
            raise ValueError("refresh clock must advance strictly")
        snap = self.source.advance(float(clock_s))
        new = self.source.handoffs[self._handoff_index:]
        for hand in new:
            mass = float(hand.get("interval_out_NH3_kg", 0.0))
            duration = float(hand.get("interval_s", 0.0))
            velocity = float(hand.get("species_mean_profile_velocity_m_s", 0.0))
            if mass < 0.0 or duration <= 0.0:
                raise RuntimeError("invalid native source handoff interval")
            if mass == 0.0:
                continue
            required = ("half_width_m", "sz_m", "cc_kg_m3", "density_kg_m3", "wc", "wa", "reference_enthalpy_J_kg")
            if any(key not in hand for key in required):
                # A direct-takeup handoff without spatial structure is kept in
                # the allocation ledger but cannot be converted to PSS state.
                self.packet_failures.append({"time_s": hand["time_s"], "status": "WITHHELD_NO_SPATIAL_HANDOFF", "mass_kg": mass})
                continue
            self.packets.append(LocalPacket(
                t0_s=float(hand["time_s"]), dt_s=duration, nh3_mass_kg=mass,
                source_rate_kg_s=float(hand.get("instantaneous_NH3_rate_kg_s", mass/duration)),
                velocity_m_s=velocity, half_width_m=float(hand["half_width_m"]),
                sz_m=float(hand["sz_m"]), cc_kg_m3=float(hand["cc_kg_m3"]),
                density_kg_m3=float(hand["density_kg_m3"]), wc=float(hand["wc"]),
                wa=float(hand["wa"]), enthalpy_j_kg=float(hand["reference_enthalpy_J_kg"]),
                line_inventory_kg_m=float(hand.get("species_line_inventory_kg_m", float("nan"))),
                mode=str(hand["mode"]),
            ))
        self._handoff_index = len(self.source.handoffs)
        self.refreshes.append(float(clock_s))
        return snap

    def _downwind(self, packet: LocalPacket):
        # Native PSS closure receives the packet's source-time mixture.
        th = deepcopy(self.source.th)
        th.ambient.humsrc = (1.0 - packet.wc - packet.wa * (1.0 + self.case.ambient.humid)) / packet.wc
        th.build_adiabatic_table(packet.wc, packet.wa, packet.enthalpy_j_kg)
        alpha = self.source.alpha
        return Downwind(
            self.source.case, th, self.source.params, alpha=alpha,
            gammaf=gamma(1.0 / (1.0 + alpha)), ustar=self.source.blanket.ustar,
            deltay=self.case.stability.deltay, betay=self.case.stability.betay,
            rhoa=th.table.rhoa,
        )

    def _pss_solution(self, packet: LocalPacket, distance_m: float) -> tuple[float, float]:
        if distance_m < 0.0:
            raise ValueError("distance must be nonnegative")
        if packet.source_rate_kg_s <= 0.0 or packet.half_width_m <= 0.0 or packet.sz_m <= 0.0:
            raise RuntimeError("packet lacks positive native PSS seed")
        dw = self._downwind(packet)
        a1 = dw.alpha1
        y = np.zeros(4)
        y[P_RHOUH] = packet.density_kg_m3 * dw.consts.ueff0 * (packet.sz_m / self.case.z0) ** a1
        y[P_SY2] = 0.0
        y[P_BEFF] = packet.half_width_m
        y[P_DH] = 0.0
        # Native TransientRun seeds PRMT(22) with the packet's source-time
        # sigma-z before its first PSS material-balance iteration.
        dw.sz_seed = packet.sz_m
        if distance_m == 0.0:
            dery = np.zeros(4)
            state = dw.pss(0.0, y, dery, packet.source_rate_kg_s)
            line = 2.0 * state.cc * state.sz * dw.gammaf / a1 * (state.bb + SQRTPI / 2.0 * state.sy)
            return float(state.cc), float(line)
        # Fixed RK2 is deliberately local and reproducible.  The evaluated
        # physics is native PSS; numerical convergence is tested by refresh
        # grids, not claimed as a native rkgst parity replacement.
        n = max(1, int(math.ceil(distance_m / self.pss_distance_step_m)))
        dx = distance_m / n
        x = 0.0
        for _ in range(n):
            d1 = np.zeros(4)
            dw.pss(x, y, d1, packet.source_rate_kg_s)
            midpoint = y + 0.5 * dx * d1
            if not np.all(np.isfinite(midpoint)) or midpoint[P_BEFF] <= 0.0:
                raise RuntimeError("nonphysical local PSS midpoint")
            d2 = np.zeros(4)
            state = dw.pss(x + 0.5 * dx, midpoint, d2, packet.source_rate_kg_s)
            y += dx * d2
            if not np.all(np.isfinite(y)) or y[P_BEFF] <= 0.0:
                raise RuntimeError("nonphysical local PSS state")
            x += dx
        d = np.zeros(4)
        state = dw.pss(distance_m, y, d, packet.source_rate_kg_s)
        line = 2.0 * state.cc * state.sz * dw.gammaf / a1 * (state.bb + SQRTPI / 2.0 * state.sy)
        return float(state.cc), float(line)

    def _pss_cc(self, packet: LocalPacket, distance_m: float) -> float:
        return self._pss_solution(packet, distance_m)[0]

    def packet_mass_consistency(self, packet: LocalPacket, *, distance_m: float) -> dict:
        """Check concentration × native profile volume against packet NH3 mass.

        ``line_inventory`` is the native source-profile NH3 kg/m.  Its
        effective volume per metre is ``line_inventory / source_cc``; finite
        packet volume is that area times ``u*dt``.  PSS produces an analogous
        downwind line integral.  Both are diagnostics: entrainment changes
        mixture volume, while contaminant mass should remain packet-owned.
        """
        cc, pss_line = self._pss_solution(packet, distance_m)
        length = packet.support_length_m
        source_volume = packet.line_inventory_kg_m / packet.cc_kg_m3 * length
        source_mass_from_cc_volume = packet.cc_kg_m3 * source_volume
        pss_volume = pss_line / cc * length if cc > 0.0 else float("nan")
        pss_mass_from_cc_volume = cc * pss_volume if math.isfinite(pss_volume) else float("nan")
        return {"distance_m": distance_m, "packet_NH3_mass_kg": packet.nh3_mass_kg,
                "support_length_m": length, "source_line_inventory_kg_m": packet.line_inventory_kg_m,
                "source_effective_volume_m3": source_volume,
                "source_cc_times_volume_kg": source_mass_from_cc_volume,
                "source_geometry_residual_kg": source_mass_from_cc_volume-packet.nh3_mass_kg,
                "pss_cc_kg_m3": cc, "pss_line_inventory_kg_m": pss_line,
                "pss_effective_volume_m3": pss_volume,
                "pss_cc_times_volume_kg": pss_mass_from_cc_volume,
                "pss_geometry_residual_kg": pss_mass_from_cc_volume-packet.nh3_mass_kg}

    def support_coverage(self, *, distance_m: float, start_s: float, end_s: float) -> dict:
        """Union finite packet time supports; gaps are never converted to zero."""
        spans=[]
        for p in self.packets:
            if p.velocity_m_s <= 0.0 or p.support_length_m <= 0.0: continue
            centre=p.t0_s+distance_m/p.velocity_m_s
            lo=max(start_s,centre-p.dt_s/2.0); hi=min(end_s,centre+p.dt_s/2.0)
            if hi>lo: spans.append((lo,hi))
        spans.sort(); merged=[]
        for lo,hi in spans:
            if not merged or lo>merged[-1][1]: merged.append([lo,hi])
            else: merged[-1][1]=max(merged[-1][1],hi)
        covered=sum(hi-lo for lo,hi in merged); gaps=[]; cursor=start_s
        for lo,hi in merged:
            if lo>cursor:gaps.append([cursor,lo])
            cursor=max(cursor,hi)
        if cursor<end_s:gaps.append([cursor,end_s])
        return {"window_s":[start_s,end_s],"coverage_s":covered,"coverage_fraction":covered/(end_s-start_s),
                "gap_count":len(gaps),"max_gap_s":max((hi-lo for lo,hi in gaps),default=0.0),"gaps_s":gaps}

    def sensor(self, *, distance_m: float, time_s: float) -> dict:
        """Evaluate actual packet positions at one current/replayed clock."""
        if not (math.isfinite(distance_m) and math.isfinite(time_s)):
            raise ValueError("finite sensor inputs required")
        active = []
        allocated = 0.0
        for packet in self.packets:
            age = time_s - packet.t0_s
            if age < 0.0 or packet.velocity_m_s <= 0.0:
                continue
            x = packet.velocity_m_s * age
            half = packet.support_length_m / 2.0
            if half == 0.0 or abs(distance_m - x) > half:
                continue
            try:
                active.append(self._pss_cc(packet, x))
                allocated += packet.nh3_mass_kg
            except Exception as exc:
                self.packet_failures.append({"time_s": packet.t0_s, "status": "WITHHELD_LOCAL_PSS_FAILURE", "message": str(exc)})
        if not active:
            return {"status": "WITHHELD_NO_PACKET_AT_RECEPTOR", "time_s": time_s,
                    "distance_m": distance_m, "physical_zero": False,
                    "reason": "no finite native packet support intersects receptor"}
        cc = float(sum(active))
        return {"status": "COMPLETED_LOCAL_NATIVE_PSS_PACKET", "time_s": time_s,
                "distance_m": distance_m, "cc_kg_m3": cc, "active_packet_count": len(active),
                "active_packet_mass_kg": allocated, "physical_zero": cc == 0.0,
                "global_ALEPH_used": False, "global_RMAX_used": False,
                "composition_conversion": "WITHHELD_PER_PACKET_MIXING_TABLE"}

    def closure(self) -> dict:
        snap = self.source.snapshot()
        source_out = float(snap["ledger"]["out_NH3"])
        allocated = float(sum(packet.nh3_mass_kg for packet in self.packets))
        withheld = float(sum(item.get("mass_kg", 0.0) for item in self.packet_failures if item.get("status") == "WITHHELD_NO_SPATIAL_HANDOFF"))
        drained = float(sum(packet.get("NH3_mass_kg", 0.0) for packet in snap["drain_packets"]))
        return {"source_out_NH3_kg": source_out, "packet_allocated_NH3_kg": allocated,
                "withheld_no_spatial_NH3_kg": withheld, "drain_NH3_kg": drained,
                "allocation_residual_kg": source_out - allocated - withheld - drained,
                "packet_count": len(self.packets), "future_source_queries": snap["future_queries"],
                "refreshes_s": self.refreshes}
