"""1-D conservative multi-species ideal-gas Euler verification candidate.

The state is [partial mass densities..., momentum density, total-energy
density].  A single immutable material law contract is required for the whole
periodic field.  The implementation is deliberately a Rusanov baseline: it
conserves these variables but does *not* promise pressure-equilibrium
preservation for diffuse contacts between different caloric ideal gases.

It has no real NH3 EOS, phase change, gravity, entrainment, source handoff,
or receptor calculation.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
import math

import numpy as np


ENERGY_BASIS = "total_internal_plus_kinetic_per_volume"


@dataclass(frozen=True)
class SpeciesLaw:
    name: str
    gas_constant_j_kg_k: float
    cv_j_kg_k: float
    u_reference_j_kg: float

    def __post_init__(self) -> None:
        values = (self.gas_constant_j_kg_k, self.cv_j_kg_k, self.u_reference_j_kg)
        if not self.name or not all(math.isfinite(value) for value in values):
            raise ValueError("finite named species law required")
        if self.gas_constant_j_kg_k <= 0 or self.cv_j_kg_k <= 0:
            raise ValueError("positive gas constant and cv required")


@dataclass(frozen=True)
class LawContract:
    species: tuple[SpeciesLaw, ...]
    reference_temperature_k: float
    reference_id: str

    def __post_init__(self) -> None:
        if not self.species or not self.reference_id or not math.isfinite(self.reference_temperature_k):
            raise ValueError("nonempty finite material contract required")
        if self.reference_temperature_k <= 0 or len({law.name for law in self.species}) != len(self.species):
            raise ValueError("positive reference temperature and unique species names required")

    @property
    def fingerprint(self) -> str:
        payload = {
            "species": [asdict(law) for law in self.species],
            "reference_temperature_k": self.reference_temperature_k,
            "reference_id": self.reference_id,
            "energy_basis": ENERGY_BASIS,
        }
        return hashlib.sha256(json.dumps(payload, sort_keys=True, allow_nan=False).encode()).hexdigest()


def state_from_primitive(
    partial_densities_kg_m3, *, velocity_m_s: float, temperature_k: float, contract: LawContract
) -> np.ndarray:
    rho_i = np.asarray(partial_densities_kg_m3, dtype=float)
    if rho_i.shape != (len(contract.species),) or not np.all(np.isfinite(rho_i)) or np.any(rho_i < 0):
        raise ValueError("finite nonnegative partial densities required")
    if rho_i.sum() <= 0 or not math.isfinite(velocity_m_s) or not math.isfinite(temperature_k) or temperature_k <= 0:
        raise ValueError("positive state density and temperature required")
    rho = float(rho_i.sum())
    internal = math.fsum(
        float(density) * (
            law.u_reference_j_kg + law.cv_j_kg_k * (temperature_k - contract.reference_temperature_k)
        )
        for density, law in zip(rho_i, contract.species)
    )
    return np.r_[rho_i, rho * velocity_m_s, internal + 0.5 * rho * velocity_m_s**2]


def primitive(state, contract: LawContract) -> dict:
    u = np.asarray(state, dtype=float)
    count = len(contract.species)
    if u.shape != (count + 2,) or not np.all(np.isfinite(u)) or np.any(u[:count] < 0):
        raise ValueError("finite conservative state with nonnegative species density required")
    rho = float(u[:count].sum())
    if rho <= 0:
        raise ValueError("positive total density required")
    velocity = float(u[count] / rho)
    kinetic = float(u[count] ** 2 / (2.0 * rho))
    internal = float(u[count + 1] - kinetic)
    capacity = math.fsum(float(density) * law.cv_j_kg_k for density, law in zip(u[:count], contract.species))
    reference = math.fsum(float(density) * law.u_reference_j_kg for density, law in zip(u[:count], contract.species))
    temperature = contract.reference_temperature_k + (internal - reference) / capacity
    if not math.isfinite(temperature) or temperature <= 0:
        raise ValueError("NONPOSITIVE_TEMPERATURE")
    gas_weight = math.fsum(float(density) * law.gas_constant_j_kg_k for density, law in zip(u[:count], contract.species))
    pressure = temperature * gas_weight
    mixture_r = gas_weight / rho
    mixture_cv = capacity / rho
    sound_speed = math.sqrt((1.0 + mixture_r / mixture_cv) * pressure / rho)
    return {
        "partial_densities_kg_m3": u[:count],
        "rho_kg_m3": rho,
        "velocity_m_s": velocity,
        "temperature_k": temperature,
        "pressure_pa": pressure,
        "sound_speed_m_s": sound_speed,
        "internal_energy_density_j_m3": internal,
    }


def physical_flux(state, contract: LawContract) -> tuple[np.ndarray, float]:
    p = primitive(state, contract)
    count = len(contract.species)
    u = np.asarray(state, dtype=float)
    velocity = p["velocity_m_s"]
    flux = np.r_[
        u[:count] * velocity,
        u[count] * velocity + p["pressure_pa"],
        (u[count + 1] + p["pressure_pa"]) * velocity,
    ]
    return flux, abs(velocity) + p["sound_speed_m_s"]


def rusanov_face(left, right, contract: LawContract) -> tuple[np.ndarray, float]:
    left_flux, left_speed = physical_flux(left, contract)
    right_flux, right_speed = physical_flux(right, contract)
    speed = max(left_speed, right_speed)
    return 0.5 * (left_flux + right_flux) - 0.5 * speed * (np.asarray(right) - np.asarray(left)), speed


def advance_periodic(field, *, dx_m: float, dt_s: float, contract: LawContract) -> dict:
    """Take one conservative periodic Euler update; reject invalid/CFL-unsafe states."""
    old = np.asarray(field, dtype=float)
    width = len(contract.species) + 2
    if old.ndim != 2 or old.shape[0] < 3 or old.shape[1] != width or not np.all(np.isfinite(old)):
        raise ValueError("finite field with at least three matched conservative cells required")
    if not math.isfinite(dx_m) or not math.isfinite(dt_s) or dx_m <= 0 or dt_s <= 0:
        raise ValueError("positive finite grid and timestep required")
    faces = []
    speeds = []
    for index in range(len(old)):
        flux, speed = rusanov_face(old[index], old[(index + 1) % len(old)], contract)
        faces.append(flux)
        speeds.append(speed)
    face_fluxes = np.asarray(faces)
    maximum_speed = float(max(speeds))
    cfl = maximum_speed * dt_s / dx_m
    if cfl > 1.0:
        raise ValueError("CFL_EXCEEDS_ONE")
    new = old - dt_s / dx_m * (face_fluxes - np.roll(face_fluxes, 1, axis=0))
    # This is a strict candidate gate: no clipping, mass repair or energy repair.
    for cell in new:
        primitive(cell, contract)
    residual = new.sum(axis=0) - old.sum(axis=0)
    return {
        "field": new,
        "face_fluxes": face_fluxes,
        "CFL": cfl,
        "maximum_wave_speed_m_s": maximum_speed,
        "periodic_global_conservation_residual": residual,
        "contract_sha256": contract.fingerprint,
        "qualification": False,
    }
