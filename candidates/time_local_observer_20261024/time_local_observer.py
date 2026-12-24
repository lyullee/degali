"""Causal parcel/observer prototype for a source-driven dense-gas surrogate.

This is intentionally *not* a port of DEGADIS/DEG3 and is not an NH3 model.
It is a small, auditable control experiment for a single question: can source
emission, observer release, transport and concentration snapshots be evaluated
without reading a later part of the source schedule?

Each emitted parcel is an ``observer`` carrying the mass from one finite source
time interval.  It is born with source state available at that instant, moves
using the local ambient transport velocity, and contributes a normalized
three-dimensional Gaussian mass distribution.  The implementation never
revises a saved snapshot after advancing time.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from math import exp, pi, sqrt
from typing import Iterable


@dataclass(frozen=True)
class RateSegment:
    start_s: float
    end_s: float
    rate_kg_s: float

    def contains(self, time_s: float) -> bool:
        return self.start_s <= time_s < self.end_s


@dataclass(frozen=True)
class PiecewiseSource:
    """Piecewise-constant mass source, evaluated only at current event time."""

    segments: tuple[RateSegment, ...]

    def rate_at(self, time_s: float) -> float:
        for segment in self.segments:
            if segment.contains(time_s):
                return segment.rate_kg_s
        return 0.0


@dataclass(frozen=True)
class Receptor:
    name: str
    x_m: float
    y_m: float = 0.0
    z_m: float = 0.0


@dataclass(frozen=True)
class Config:
    release_dt_s: float
    transport_dt_s: float
    end_s: float
    wind_m_s: float = 2.0
    diffusivity_x_m2_s: float = 0.25
    diffusivity_y_m2_s: float = 0.15
    diffusivity_z_m2_s: float = 0.10
    initial_sigma_m: float = 0.30
    source_radius_m: float = 1.0
    # Synthetic source expansion.  It depends on accumulated *past* emission
    # only and is included to exercise a time-local changing source geometry.
    radius_growth_m_per_sqrt_kg: float = 0.03
    domain_x_m: float = 1.0e6

    def validate(self) -> None:
        if min(self.release_dt_s, self.transport_dt_s, self.end_s, self.wind_m_s,
               self.initial_sigma_m, self.source_radius_m, self.domain_x_m) <= 0:
            raise ValueError("positive clock, transport, geometry and domain required")
        if any(value < 0 for value in (self.diffusivity_x_m2_s,
                                       self.diffusivity_y_m2_s,
                                       self.diffusivity_z_m2_s,
                                       self.radius_growth_m_per_sqrt_kg)):
            raise ValueError("diffusivities and source growth must be nonnegative")
        ratio = self.release_dt_s / self.transport_dt_s
        if abs(ratio - round(ratio)) > 1e-12:
            raise ValueError("release_dt_s must be an integer multiple of transport_dt_s")


@dataclass
class Parcel:
    birth_s: float
    mass_kg: float
    source_radius_m: float
    x_m: float = 0.0
    age_s: float = 0.0

    def advance(self, dt_s: float, wind_m_s: float) -> None:
        self.x_m += wind_m_s * dt_s
        self.age_s += dt_s


@dataclass(frozen=True)
class Ledger:
    emitted_kg: float
    active_kg: float
    outflow_kg: float
    residual_kg: float
    parcels_emitted: int
    parcels_active: int


def _gaussian_3d(parcel: Parcel, receptor: Receptor, cfg: Config) -> float:
    """Return parcel mass concentration [kg/m3]; integral over space is mass."""
    age = parcel.age_s
    sx = sqrt(cfg.initial_sigma_m**2 + 2.0 * cfg.diffusivity_x_m2_s * age)
    sy = sqrt((cfg.initial_sigma_m + parcel.source_radius_m * 0.20)**2
              + 2.0 * cfg.diffusivity_y_m2_s * age)
    sz = sqrt((cfg.initial_sigma_m + parcel.source_radius_m * 0.10)**2
              + 2.0 * cfg.diffusivity_z_m2_s * age)
    dx, dy, dz = receptor.x_m - parcel.x_m, receptor.y_m, receptor.z_m
    exponent = -0.5 * ((dx / sx)**2 + (dy / sy)**2 + (dz / sz)**2)
    return parcel.mass_kg * exp(exponent) / ((2.0 * pi) ** 1.5 * sx * sy * sz)


class CausalParcelRun:
    """Chronological source-to-observer transport experiment.

    Calling :meth:`advance_to` only evaluates ``source.rate_at`` at event times
    no later than the requested time.  Returned snapshots are immutable scalar
    records; a later source change cannot update earlier records.
    """

    def __init__(self, source: PiecewiseSource, cfg: Config) -> None:
        cfg.validate()
        self.source, self.cfg = source, cfg
        self.time_s = 0.0
        self._next_release_s = 0.0
        self._parcels: list[Parcel] = []
        self._emitted_kg = 0.0
        self._outflow_kg = 0.0
        self._parcel_count = 0

    def _emit_at_current_time(self) -> None:
        rate = self.source.rate_at(self.time_s)
        mass = rate * self.cfg.release_dt_s
        if mass < 0:
            raise ValueError("negative source rates are not permitted")
        # The state used at birth is current/past-only.  In particular, it is
        # not based on final source radius or a terminal source handoff.
        radius = self.cfg.source_radius_m + self.cfg.radius_growth_m_per_sqrt_kg * sqrt(self._emitted_kg)
        if mass > 0:
            self._parcels.append(Parcel(self.time_s, mass, radius))
            self._emitted_kg += mass
            self._parcel_count += 1

    def _advance_one_step(self) -> None:
        cfg = self.cfg
        if abs(self.time_s - self._next_release_s) < 1e-10:
            self._emit_at_current_time()
            self._next_release_s += cfg.release_dt_s
        for parcel in self._parcels:
            parcel.advance(cfg.transport_dt_s, cfg.wind_m_s)
        retained = []
        for parcel in self._parcels:
            if parcel.x_m - 4.0 * cfg.initial_sigma_m > cfg.domain_x_m:
                self._outflow_kg += parcel.mass_kg
            else:
                retained.append(parcel)
        self._parcels = retained
        self.time_s += cfg.transport_dt_s

    def advance_to(self, target_s: float) -> None:
        if target_s < self.time_s - 1e-10:
            raise ValueError("causal run cannot move backward in time")
        if target_s > self.cfg.end_s + 1e-10:
            raise ValueError("target exceeds configured end_s")
        while self.time_s < target_s - 1e-10:
            self._advance_one_step()
        if abs(self.time_s - target_s) > 1e-8:
            raise ValueError("snapshot times must be multiples of transport_dt_s")

    def concentrations(self, receptors: Iterable[Receptor]) -> dict[str, float]:
        return {r.name: sum(_gaussian_3d(parcel, r, self.cfg) for parcel in self._parcels)
                for r in receptors}

    def ledger(self) -> Ledger:
        active = sum(parcel.mass_kg for parcel in self._parcels)
        return Ledger(
            emitted_kg=self._emitted_kg,
            active_kg=active,
            outflow_kg=self._outflow_kg,
            residual_kg=self._emitted_kg - active - self._outflow_kg,
            parcels_emitted=self._parcel_count,
            parcels_active=len(self._parcels),
        )


def run_snapshots(source: PiecewiseSource, cfg: Config, receptors: tuple[Receptor, ...],
                  snapshot_times_s: Iterable[float]) -> dict:
    """Run monotonically through requested snapshots and return JSON-safe data."""
    run = CausalParcelRun(source, cfg)
    snapshots = []
    for time_s in snapshot_times_s:
        run.advance_to(float(time_s))
        snapshots.append({"time_s": float(time_s), "concentration_kg_m3": run.concentrations(receptors),
                          "ledger": asdict(run.ledger())})
    return {
        "prototype": "causal_time_local_parcel_observer_not_degadis_not_nh3_validation",
        "config": asdict(cfg),
        "source_segments": [asdict(s) for s in source.segments],
        "receptors": [asdict(r) for r in receptors],
        "snapshots": snapshots,
    }
