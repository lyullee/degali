"""Restricted 1-D pressure-equilibrium contact diagnostic.

This candidate uses a contact-resolving HLLC total Euler flux and transports
phase masses and volume fraction using the HLLC contact-side composition.  It
is intentionally a narrow caloric-ideal-gas numerical experiment, not an
NH3-air release, mixing, source, or receptor model.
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
            raise ValueError("finite named material with positive R/cv required")


@dataclass(frozen=True)
class Contract:
    materials: tuple[Material, Material]
    reference_temperature_k: float
    reference_id: str

    def __post_init__(self):
        if (len(self.materials) != 2 or len({m.name for m in self.materials}) != 2
                or not math.isfinite(self.reference_temperature_k) or self.reference_temperature_k <= 0
                or not self.reference_id):
            raise ValueError("two distinct materials and a valid reference are required")

    @property
    def fingerprint(self):
        record = {
            "materials": [asdict(material) for material in self.materials],
            "reference_temperature_k": self.reference_temperature_k,
            "reference_id": self.reference_id,
            "alpha_transport": "HLLC-contact-side plus Kapila-style source",
        }
        return hashlib.sha256(json.dumps(record, sort_keys=True, allow_nan=False).encode()).hexdigest()


def primitive(q, contract: Contract):
    q = np.asarray(q, dtype=float)
    if q.shape != (5,) or not np.all(np.isfinite(q)):
        raise ValueError("finite 5-vector required")
    alpha = float(q[0])
    masses = q[1:3]
    volume_fractions = np.array((alpha, 1.0 - alpha))
    if not 0.0 <= alpha <= 1.0 or np.any(masses < 0.0) or masses.sum() <= 0.0:
        raise ValueError("bounded alpha and nonnegative phase masses required")
    # A nonzero, arbitrarily small volume fraction with a correspondingly
    # nonzero phase mass is a valid mixed state.  The check itself never
    # changes state.  It only treats an O(1e-12) *relative* phase-mass roundoff
    # beside an exactly pure alpha as zero; without that recognition a binary
    # floating-point cancellation is falsely labelled a material phase.
    phase_mass_roundoff = 1e-12 * float(masses.sum())
    if np.any((volume_fractions == 0.0) & (masses > phase_mass_roundoff)):
        raise ValueError("MASS_WITHOUT_PHASE_VOLUME")
    if np.any((volume_fractions > 0.0) & (masses < 0.0)):
        raise ValueError("PHASE_VOLUME_MASS_MISMATCH")
    rho = float(masses.sum())
    velocity = float(q[3] / rho)
    internal_energy = float(q[4] - q[3] ** 2 / (2.0 * rho))
    offset = math.fsum(
        float(mass) * (material.u_reference_j_kg - material.cv_j_kg_k * contract.reference_temperature_k)
        for mass, material in zip(masses, contract.materials)
    )
    compliance = math.fsum(
        float(vf) * material.cv_j_kg_k / material.gas_constant_j_kg_k
        for vf, material in zip(volume_fractions, contract.materials)
    )
    pressure = (internal_energy - offset) / compliance
    if not math.isfinite(pressure) or pressure <= 0.0:
        raise ValueError("NONPOSITIVE_PRESSURE")
    taus = []
    for mass, vf, material in zip(masses, volume_fractions, contract.materials):
        gamma = 1.0 + material.gas_constant_j_kg_k / material.cv_j_kg_k
        if vf == 0.0 and mass <= phase_mass_roundoff:
            taus.append(1.0 / (gamma * pressure))
            continue
        material_density = mass / vf
        temperature = pressure / (material_density * material.gas_constant_j_kg_k)
        if not math.isfinite(temperature) or temperature <= 0.0:
            raise ValueError("NONPOSITIVE_PHASE_TEMPERATURE")
        taus.append(1.0 / (gamma * pressure))
    tau = volume_fractions[0] * taus[0] + volume_fractions[1] * taus[1]
    sound_speed = math.sqrt(1.0 / (rho * tau))
    phi = alpha * (1.0 - alpha) * (taus[1] - taus[0]) / tau
    return {
        "alpha": alpha,
        "masses": masses,
        "rho": rho,
        "velocity": velocity,
        "pressure": pressure,
        "internal_energy": internal_energy,
        "sound_speed": sound_speed,
        "phi": phi,
    }


def state_from_common_pressure(*, alpha, pressure_pa, temperatures_k, velocity_m_s, contract: Contract):
    temperatures = np.asarray(temperatures_k, dtype=float)
    volume_fractions = np.array((alpha, 1.0 - alpha))
    if (not 0.0 <= alpha <= 1.0 or not math.isfinite(pressure_pa) or pressure_pa <= 0.0
            or temperatures.shape != (2,) or np.any(~np.isfinite(temperatures)) or np.any(temperatures <= 0.0)
            or not math.isfinite(velocity_m_s)):
        raise ValueError("valid common-pressure primitive required")
    masses = np.array([
        vf * pressure_pa / (material.gas_constant_j_kg_k * temperature)
        for vf, material, temperature in zip(volume_fractions, contract.materials, temperatures)
    ])
    internal = math.fsum(
        float(mass) * (material.u_reference_j_kg + material.cv_j_kg_k * (temperature - contract.reference_temperature_k))
        for mass, material, temperature in zip(masses, contract.materials, temperatures)
    )
    rho = float(masses.sum())
    return np.array((alpha, masses[0], masses[1], rho * velocity_m_s, internal + 0.5 * rho * velocity_m_s ** 2))


def _total_state(q):
    q = np.asarray(q, dtype=float)
    return np.array((q[1] + q[2], q[3], q[4]))


def _total_flux(q, p):
    total = _total_state(q)
    rho, momentum, energy = total
    velocity = momentum / rho
    return np.array((momentum, momentum * velocity + p, (energy + p) * velocity))


def hllc_face(left, right, contract: Contract):
    """Return compatible [m1,m2,momentum,energy] and alpha transport fluxes."""
    L = primitive(left, contract)
    R = primitive(right, contract)
    u_left, u_right = L["velocity"], R["velocity"]
    # Exact pressure/velocity contacts have a known physical flux.  Taking it
    # directly avoids a round-off sign choice at S*=0 from turning a static
    # contact into a tiny, nonphysical phase transport.  This is part of the
    # face-flux definition, not a post-update correction.
    pressure_scale = max(abs(L["pressure"]), abs(R["pressure"]), 1.0)
    velocity_scale = max(abs(u_left), abs(u_right), 1.0)
    if abs(L["pressure"] - R["pressure"]) <= 1e-6 * pressure_scale and abs(u_left - u_right) <= 1e-6 * velocity_scale:
        if u_left >= 0.0:
            donor = L
            donor_q = left
        else:
            donor = R
            donor_q = right
        total_flux = _total_flux(donor_q, donor["pressure"])
        composition = donor["masses"] / donor["rho"]
        return {
            "conservative_flux": np.array((composition[0] * total_flux[0], composition[1] * total_flux[0], total_flux[1], total_flux[2])),
            "alpha_transport_flux": donor["velocity"] * donor["alpha"],
            "face_velocity": donor["velocity"],
            "max_speed": abs(donor["velocity"]) + donor["sound_speed"],
        }
    s_left = min(u_left - L["sound_speed"], u_right - R["sound_speed"])
    s_right = max(u_left + L["sound_speed"], u_right + R["sound_speed"])
    denominator = L["rho"] * (s_left - u_left) - R["rho"] * (s_right - u_right)
    if not math.isfinite(denominator) or abs(denominator) < 1e-14:
        raise ValueError("HLLC_DEGENERATE_WAVE_SPEED")
    s_contact = (R["pressure"] - L["pressure"] + L["rho"] * u_left * (s_left - u_left)
                 - R["rho"] * u_right * (s_right - u_right)) / denominator
    if not math.isfinite(s_contact):
        raise ValueError("HLLC_NONFINITE_CONTACT_SPEED")
    f_left = _total_flux(left, L["pressure"])
    f_right = _total_flux(right, R["pressure"])
    total_left = _total_state(left)
    total_right = _total_state(right)
    if s_left >= 0.0:
        total_flux = f_left
        composition = L["masses"] / L["rho"]
        alpha_side = L["alpha"]
        transport_velocity = u_left
    elif s_contact >= 0.0:
        rho_star = L["rho"] * (s_left - u_left) / (s_left - s_contact)
        p_star = L["pressure"] + L["rho"] * (s_left - u_left) * (s_contact - u_left)
        energy_star = ((s_left - u_left) * total_left[2] - L["pressure"] * u_left + p_star * s_contact) / (s_left - s_contact)
        star = np.array((rho_star, rho_star * s_contact, energy_star))
        total_flux = f_left + s_left * (star - total_left)
        composition = L["masses"] / L["rho"]
        alpha_side = L["alpha"]
        transport_velocity = s_contact
    elif s_right > 0.0:
        rho_star = R["rho"] * (s_right - u_right) / (s_right - s_contact)
        p_star = R["pressure"] + R["rho"] * (s_right - u_right) * (s_contact - u_right)
        energy_star = ((s_right - u_right) * total_right[2] - R["pressure"] * u_right + p_star * s_contact) / (s_right - s_contact)
        star = np.array((rho_star, rho_star * s_contact, energy_star))
        total_flux = f_right + s_right * (star - total_right)
        composition = R["masses"] / R["rho"]
        alpha_side = R["alpha"]
        transport_velocity = s_contact
    else:
        total_flux = f_right
        composition = R["masses"] / R["rho"]
        alpha_side = R["alpha"]
        transport_velocity = u_right
    phase_flux = composition * total_flux[0]
    if not np.all(np.isfinite(phase_flux)) or not np.all(np.isfinite(total_flux)):
        raise ValueError("HLLC_NONFINITE_FLUX")
    return {
        "conservative_flux": np.array((phase_flux[0], phase_flux[1], total_flux[1], total_flux[2])),
        "alpha_transport_flux": transport_velocity * alpha_side,
        "face_velocity": transport_velocity,
        "max_speed": max(abs(s_left), abs(s_right)),
    }


def advance_periodic(field, *, dx_m, dt_s, contract: Contract):
    old = np.asarray(field, dtype=float)
    if old.ndim != 2 or old.shape[0] < 3 or old.shape[1] != 5 or not np.all(np.isfinite(old)):
        raise ValueError("finite periodic 5-state field required")
    if not all(math.isfinite(value) for value in (dx_m, dt_s)) or min(dx_m, dt_s) <= 0.0:
        raise ValueError("positive dx/dt required")
    faces = [hllc_face(old[i], old[(i + 1) % len(old)], contract) for i in range(len(old))]
    conservative_flux = np.asarray([face["conservative_flux"] for face in faces])
    alpha_flux = np.asarray([face["alpha_transport_flux"] for face in faces])
    face_velocity = np.asarray([face["face_velocity"] for face in faces])
    cfl = max(face["max_speed"] for face in faces) * dt_s / dx_m
    if cfl > 1.0:
        raise ValueError("CFL_EXCEEDS_ONE")
    new = old.copy()
    new[:, 1:] = old[:, 1:] - dt_s / dx_m * (conservative_flux - np.roll(conservative_flux, 1, axis=0))
    divergence = (face_velocity - np.roll(face_velocity, 1)) / dx_m
    advective_derivative = (alpha_flux - np.roll(alpha_flux, 1)) / dx_m - old[:, 0] * divergence
    phi = np.asarray([primitive(cell, contract)["phi"] for cell in old])
    new[:, 0] = old[:, 0] - dt_s * (advective_derivative + phi * divergence)
    for cell in new:
        primitive(cell, contract)
    return {
        "field": new,
        "CFL": cfl,
        "max_wave_speed": max(face["max_speed"] for face in faces),
        "conserved_mass_momentum_energy_residual": new[:, 1:].sum(axis=0) - old[:, 1:].sum(axis=0),
        "qualification": False,
        "contract_sha256": contract.fingerprint,
    }
