"""Two-material isobaric volume-fraction Euler contact candidate.

State: [alpha_1, m1, m2, momentum, total energy] per unit volume.  The
closure retains material sub-volumes and imposes one pressure, but permits two
temperatures.  It is an ideal-gas contact diagnostic, not an NH3 EOS/VLE or
general miscible-flow solver.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import numpy as np


@dataclass(frozen=True)
class Material:
    name: str
    gas_constant_j_kg_k: float
    cv_j_kg_k: float
    u_reference_j_kg: float

    def __post_init__(self):
        values = (self.gas_constant_j_kg_k, self.cv_j_kg_k, self.u_reference_j_kg)
        if not self.name or not all(math.isfinite(v) for v in values) or min(values[:2]) <= 0:
            raise ValueError("finite named material with positive R and cv required")


@dataclass(frozen=True)
class IsobaricContract:
    materials: tuple[Material, Material]
    reference_temperature_k: float
    reference_id: str

    def __post_init__(self):
        if (len(self.materials) != 2 or len({m.name for m in self.materials}) != 2
                or not math.isfinite(self.reference_temperature_k)
                or self.reference_temperature_k <= 0 or not self.reference_id):
            raise ValueError("two distinct materials and a positive reference required")

    @property
    def fingerprint(self):
        payload = {"materials": [asdict(m) for m in self.materials],
                   "reference_temperature_k": self.reference_temperature_k,
                   "reference_id": self.reference_id,
                   "closure": "two_material_isobaric_volume_fraction_contact_candidate"}
        return hashlib.sha256(json.dumps(payload, sort_keys=True, allow_nan=False).encode()).hexdigest()


def primitive(state, contract: IsobaricContract):
    q = np.asarray(state, float)
    if q.shape != (5,) or not np.all(np.isfinite(q)):
        raise ValueError("finite five-variable state required")
    alpha = float(q[0]); masses = q[1:3]; volumes = np.array((alpha, 1 - alpha))
    if not 0 <= alpha <= 1 or np.any(masses < 0) or masses.sum() <= 0:
        raise ValueError("bounded alpha and nonnegative material masses required")
    if np.any((volumes < 1e-14) & (masses > 1e-12)):
        raise ValueError("MASS_WITHOUT_MATERIAL_VOLUME")
    density = float(masses.sum()); velocity = float(q[3] / density)
    internal = float(q[4] - q[3] ** 2 / (2 * density))
    offset = math.fsum(float(m) * (law.u_reference_j_kg - law.cv_j_kg_k * contract.reference_temperature_k)
                       for m, law in zip(masses, contract.materials))
    compliance = math.fsum(float(a) * law.cv_j_kg_k / law.gas_constant_j_kg_k
                           for a, law in zip(volumes, contract.materials))
    pressure = (internal - offset) / compliance
    if not math.isfinite(pressure) or pressure <= 0:
        raise ValueError("NONPOSITIVE_ISOBARIC_CLOSURE_PRESSURE")
    temperatures = []; speeds = []
    for mass, volume, law in zip(masses, volumes, contract.materials):
        # Roundoff-scale diffusion at a pure interface is treated as absent;
        # a resolved nonzero material volume with no mass remains a hard error.
        if volume <= 1e-8 and mass <= 1e-12:
            temperatures.append(float("nan")); continue
        if mass <= 1e-12:
            raise ValueError("MATERIAL_VOLUME_WITHOUT_MASS")
        temp = pressure / ((mass / volume) * law.gas_constant_j_kg_k)
        if not math.isfinite(temp) or temp <= 0:
            raise ValueError("NONPOSITIVE_MATERIAL_TEMPERATURE")
        temperatures.append(temp)
        speeds.append(math.sqrt((1 + law.gas_constant_j_kg_k / law.cv_j_kg_k) * law.gas_constant_j_kg_k * temp))
    return {"alpha_1": alpha, "partial_densities_kg_m3": masses, "velocity_m_s": velocity,
            "pressure_pa": pressure, "material_temperatures_k": temperatures,
            "maximum_material_sound_speed_m_s": max(speeds),
            "internal_energy_density_j_m3": internal}


def state_from_material_pressures(*, alpha_1, pressure_pa, temperatures_k, velocity_m_s, contract: IsobaricContract):
    temps = np.asarray(temperatures_k, float); volumes = np.array((alpha_1, 1 - alpha_1))
    if (not 0 <= alpha_1 <= 1 or not math.isfinite(pressure_pa) or pressure_pa <= 0
            or temps.shape != (2,) or np.any(~np.isfinite(temps)) or np.any(temps <= 0)
            or not math.isfinite(velocity_m_s)):
        raise ValueError("valid common-pressure two-material primitive state required")
    masses = np.array([a * pressure_pa / (law.gas_constant_j_kg_k * temp)
                       for a, law, temp in zip(volumes, contract.materials, temps)])
    internal = math.fsum(float(m) * (law.u_reference_j_kg + law.cv_j_kg_k * (temp - contract.reference_temperature_k))
                         for m, law, temp in zip(masses, contract.materials, temps))
    density = float(masses.sum())
    return np.array((alpha_1, masses[0], masses[1], density * velocity_m_s,
                     internal + .5 * density * velocity_m_s ** 2))


def physical_flux(state, contract):
    p = primitive(state, contract); q = np.asarray(state, float); u = p["velocity_m_s"]
    return np.array((q[0] * u, q[1] * u, q[2] * u, q[3] * u + p["pressure_pa"],
                     (q[4] + p["pressure_pa"]) * u)), abs(u) + p["maximum_material_sound_speed_m_s"]


def advance_periodic(field, *, dx_m, dt_s, contract: IsobaricContract):
    old = np.asarray(field, float)
    if old.ndim != 2 or old.shape[0] < 3 or old.shape[1] != 5 or not np.all(np.isfinite(old)):
        raise ValueError("finite periodic five-variable field required")
    if not all(math.isfinite(v) for v in (dx_m, dt_s)) or min(dx_m, dt_s) <= 0:
        raise ValueError("positive grid and step required")
    entries = [(*physical_flux(old[i], contract), i) for i in range(len(old))]
    fluxes = []; speeds = []
    for i in range(len(old)):
        fl, al, _ = entries[i]; fr, ar, _ = entries[(i + 1) % len(old)]
        speed = max(al, ar)
        fluxes.append(.5 * (fl + fr) - .5 * speed * (old[(i + 1) % len(old)] - old[i]))
        speeds.append(speed)
    fluxes = np.asarray(fluxes); cfl = max(speeds) * dt_s / dx_m
    if cfl > 1: raise ValueError("CFL_EXCEEDS_ONE")
    new = old - dt_s / dx_m * (fluxes - np.roll(fluxes, 1, axis=0))
    for cell in new: primitive(cell, contract)
    return {"field": new, "CFL": cfl, "maximum_wave_speed_m_s": max(speeds),
            "conserved_mass_momentum_energy_residual": new[:, 1:].sum(axis=0) - old[:, 1:].sum(axis=0),
            "alpha_sum_change": float(new[:, 0].sum() - old[:, 0].sum()),
            "contract_sha256": contract.fingerprint, "qualification": False}
