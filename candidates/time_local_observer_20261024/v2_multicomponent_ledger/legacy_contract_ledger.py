"""Past-only prescribed-source component and reference-heat ledger.

This candidate intentionally stops before thermodynamics and dispersion.  It
adapts the warm098 legacy source contract without treating its reference
enthalpy as an EOS state.  It is not a DEGADIS reimplementation or an NH3
dispersion model.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class PrimitiveFlux:
    """Instantaneous legacy primitives; H is reference enthalpy [J/kg mixture]."""
    nh3_kg_s: float
    nh3_mass_fraction: float
    legacy_h_j_kg_mixture: float
    radius_m: float


@dataclass(frozen=True)
class IntegratedFlux:
    nh3_kg: float
    mixture_kg: float
    dry_air_kg: float
    apparent_water_kg: float
    legacy_reference_heat_j: float

    def __add__(self, other: "IntegratedFlux") -> "IntegratedFlux":
        return IntegratedFlux(**{name: getattr(self, name) + getattr(other, name)
                                 for name in self.__dataclass_fields__})

    @classmethod
    def zero(cls) -> "IntegratedFlux":
        return cls(0.0, 0.0, 0.0, 0.0, 0.0)


class LegacyContractSource:
    """Read-only adapter for the v1 prescribed legacy-source contract.

    Interpolation follows the contract exactly: q, w and H are interpolated as
    primitives, then mixture q/w and heat qH/w are derived at quadrature nodes.
    No value outside the recorded source clock is available.
    """

    def __init__(self, *, time_s, rate, wc, enthalpy, radius, humidity: float,
                 provenance: dict | None = None) -> None:
        self.time_s = np.asarray(time_s, dtype=float)
        self.rate = np.asarray(rate, dtype=float)
        self.wc = np.asarray(wc, dtype=float)
        self.enthalpy = np.asarray(enthalpy, dtype=float)
        self.radius = np.asarray(radius, dtype=float)
        self.humidity = float(humidity)
        self.provenance = provenance or {}
        if len(self.time_s) < 2 or any(len(x) != len(self.time_s) for x in
                                       (self.rate, self.wc, self.enthalpy, self.radius)):
            raise ValueError("same-length source primitives with at least two samples required")
        if not np.all(np.diff(self.time_s) > 0) or np.any(self.rate < 0) or np.any((self.wc <= 0) | (self.wc > 1)):
            raise ValueError("monotone clock, nonnegative q and 0<w<=1 required")
        if not 0 <= self.humidity < 1:
            raise ValueError("ambient humidity must be in [0, 1)")

    @classmethod
    def from_contract(cls, contract_path: str | Path) -> "LegacyContractSource":
        path = Path(contract_path)
        contract = json.loads(path.read_text(encoding="utf-8"))
        if contract.get("schema") != "ammonia-risk/prescribed-legacy-source-handoff/v1":
            raise ValueError("unsupported contract schema")
        source_path = Path(contract["source_arrays"])
        digest = hashlib.sha256(source_path.read_bytes()).hexdigest()
        if digest != contract["source_arrays_sha256"]:
            raise ValueError("source-array SHA-256 mismatch")
        with np.load(source_path) as source:
            arrays = {name: source[name].copy() for name in ("time", "rate", "wc", "enthalpy", "radius")}
        return cls(time_s=arrays["time"], rate=arrays["rate"], wc=arrays["wc"],
                   enthalpy=arrays["enthalpy"], radius=arrays["radius"],
                   humidity=contract["ambient"]["humid"], provenance={
                       "contract_path": str(path), "contract_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                       "source_arrays": str(source_path), "source_arrays_sha256": digest,
                       "reference_heat": "legacy referenced; no EOS conversion performed",
                   })

    @property
    def start_s(self) -> float:
        return float(self.time_s[0])

    @property
    def end_s(self) -> float:
        return float(self.time_s[-1])

    def primitive_at(self, time_s: float) -> PrimitiveFlux:
        if time_s < self.start_s or time_s > self.end_s:
            raise ValueError("no extrapolation outside prescribed source record")
        return PrimitiveFlux(
            nh3_kg_s=float(np.interp(time_s, self.time_s, self.rate)),
            nh3_mass_fraction=float(np.interp(time_s, self.time_s, self.wc)),
            legacy_h_j_kg_mixture=float(np.interp(time_s, self.time_s, self.enthalpy)),
            radius_m=float(np.interp(time_s, self.time_s, self.radius)),
        )

    def integrate(self, start_s: float, end_s: float, *, quadrature_order: int = 32) -> IntegratedFlux:
        """Integrate only the requested time interval, splitting at source knots."""
        if start_s < self.start_s or end_s > self.end_s or end_s < start_s:
            raise ValueError("requested interval outside prescribed source record")
        if start_s == end_s:
            return IntegratedFlux.zero()
        nodes, weights = np.polynomial.legendre.leggauss(quadrature_order)
        cuts = np.r_[start_s, self.time_s[(self.time_s > start_s) & (self.time_s < end_s)], end_s]
        total = IntegratedFlux.zero()
        for left, right in zip(cuts[:-1], cuts[1:], strict=True):
            t = 0.5 * (right - left) * nodes + 0.5 * (left + right)
            q = np.interp(t, self.time_s, self.rate)
            w = np.interp(t, self.time_s, self.wc)
            h = np.interp(t, self.time_s, self.enthalpy)
            mixture = q / w
            scale = 0.5 * (right - left)
            nh3 = float(scale * np.dot(weights, q))
            mix = float(scale * np.dot(weights, mixture))
            heat = float(scale * np.dot(weights, mixture * h))
            carrier = mix - nh3
            dry = carrier / (1.0 + self.humidity)
            total = total + IntegratedFlux(nh3, mix, dry, self.humidity * dry, heat)
        return total


@dataclass(frozen=True)
class Packet:
    start_s: float
    end_s: float
    source_radius_m: float
    inventory: IntegratedFlux


class CausalSourcePacketLedger:
    """Chronological packet bookkeeper with no future-source closure.

    It represents a source packet released during each interval.  It has no
    EOS, force, entrainment or dispersion update; those require a separately
    closed receiving physics model.
    """

    def __init__(self, source: LegacyContractSource, packet_dt_s: float) -> None:
        if packet_dt_s <= 0:
            raise ValueError("positive packet interval required")
        self.source, self.packet_dt_s = source, float(packet_dt_s)
        self.time_s = source.start_s
        self._packets: list[Packet] = []
        self._emitted = IntegratedFlux.zero()

    def advance_to(self, target_s: float) -> None:
        if target_s < self.time_s or target_s > self.source.end_s:
            raise ValueError("causal ledger can only advance within source record")
        while self.time_s < target_s:
            end = min(self.time_s + self.packet_dt_s, target_s)
            inventory = self.source.integrate(self.time_s, end)
            midpoint = 0.5 * (self.time_s + end)
            self._packets.append(Packet(self.time_s, end, self.source.primitive_at(midpoint).radius_m, inventory))
            self._emitted = self._emitted + inventory
            self.time_s = end

    def ledger(self) -> dict:
        stored = IntegratedFlux.zero()
        for packet in self._packets:
            stored = stored + packet.inventory
        residual = {name: getattr(self._emitted, name) - getattr(stored, name)
                    for name in self._emitted.__dataclass_fields__}
        return {"emitted": asdict(self._emitted), "stored_packets": asdict(stored),
                "residual": residual, "packet_count": len(self._packets), "time_s": self.time_s}
