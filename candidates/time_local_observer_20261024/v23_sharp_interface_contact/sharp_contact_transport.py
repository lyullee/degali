"""Exact 1-D transport of a prescribed, pressure-equilibrated material contact.

This is an interface-tracking verification operator, not a homogeneous-mixture
EOS solver.  Each constituent retains its own volume, density, temperature and
caloric law.  It can therefore transport a *prescribed uniform* velocity and
pressure-equilibrium contact without numerically mixing different ideal-gas
laws.  It deliberately has no shock, pressure-flux, entrainment, gravity,
phase-change, or NH3 source-receiver implementation.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class IdealMaterial:
    name: str
    gas_constant_j_kg_k: float
    cv_j_kg_k: float
    u_reference_j_kg: float
    temperature_k: float

    def __post_init__(self) -> None:
        values = (
            self.gas_constant_j_kg_k,
            self.cv_j_kg_k,
            self.u_reference_j_kg,
            self.temperature_k,
        )
        if not self.name or not all(math.isfinite(value) for value in values):
            raise ValueError("finite named material law required")
        if self.gas_constant_j_kg_k <= 0 or self.cv_j_kg_k <= 0 or self.temperature_k <= 0:
            raise ValueError("positive ideal-gas constants and temperature required")

    def density_at_pressure(self, pressure_pa: float) -> float:
        if not math.isfinite(pressure_pa) or pressure_pa <= 0:
            raise ValueError("positive pressure required")
        return pressure_pa / (self.gas_constant_j_kg_k * self.temperature_k)

    def specific_internal_energy(self, reference_temperature_k: float) -> float:
        if not math.isfinite(reference_temperature_k) or reference_temperature_k <= 0:
            raise ValueError("positive reference temperature required")
        return self.u_reference_j_kg + self.cv_j_kg_k * (
            self.temperature_k - reference_temperature_k
        )


def _overlap(left: float, right: float, start: float, stop: float) -> float:
    return max(0.0, min(right, stop) - max(left, start))


def _periodic_piece_overlap(
    left: float, right: float, material_left: float, material_right: float, length_m: float
) -> float:
    """Length of a cell interval covered by a periodically repeated material interval."""
    if not 0 <= material_left <= material_right <= length_m:
        raise ValueError("material interval outside periodic domain")
    covered = 0.0
    for shift in (-length_m, 0.0, length_m):
        covered += _overlap(left, right, material_left + shift, material_right + shift)
    return covered


def translate_contact(
    *,
    cells: int,
    length_m: float,
    material_a: IdealMaterial,
    material_b: IdealMaterial,
    initial_a_extent_m: float,
    pressure_pa: float,
    velocity_m_s: float,
    elapsed_s: float,
    reference_temperature_k: float,
) -> dict:
    """Return exact cell inventories for periodic translation of a sharp two-material contact.

    The material-a interval is [0, initial_a_extent_m) at time zero and is
    translated rigidly.  The returned cell state keeps separate partial
    volumes, so a contact cell never invokes a fictitious homogeneous EOS.
    """
    scalars = (length_m, initial_a_extent_m, pressure_pa, velocity_m_s, elapsed_s, reference_temperature_k)
    if cells < 2 or not all(math.isfinite(value) for value in scalars):
        raise ValueError("finite contact geometry and time required")
    if length_m <= 0 or not 0 < initial_a_extent_m < length_m or pressure_pa <= 0 or reference_temperature_k <= 0:
        raise ValueError("valid positive geometry, pressure and reference required")

    dx = length_m / cells
    shift = (velocity_m_s * elapsed_s) % length_m
    # In a co-moving periodic interval, material A covers this unwrapped interval.
    a_start = shift
    a_stop = shift + initial_a_extent_m
    rho_a = material_a.density_at_pressure(pressure_pa)
    rho_b = material_b.density_at_pressure(pressure_pa)
    e_a = material_a.specific_internal_energy(reference_temperature_k)
    e_b = material_b.specific_internal_energy(reference_temperature_k)

    partial_volumes = np.zeros((cells, 2), dtype=float)
    inventories = np.zeros((cells, 5), dtype=float)
    # Conserved columns: m_a, m_b, momentum, internal energy, total energy.
    for index in range(cells):
        left = index * dx
        right = left + dx
        # A may wrap once.  Sum both unwrapped pieces, then take B as the remainder.
        va = _periodic_piece_overlap(left, right, a_start, min(a_stop, length_m), length_m)
        if a_stop > length_m:
            va += _periodic_piece_overlap(left, right, 0.0, a_stop - length_m, length_m)
        vb = dx - va
        if va < -1e-13 or vb < -1e-13:
            raise RuntimeError("invalid contact volume partition")
        va = max(va, 0.0)
        vb = max(vb, 0.0)
        ma = rho_a * va
        mb = rho_b * vb
        mass = ma + mb
        momentum = mass * velocity_m_s
        internal = ma * e_a + mb * e_b
        total = internal + 0.5 * mass * velocity_m_s**2
        partial_volumes[index] = (va, vb)
        inventories[index] = (ma, mb, momentum, internal, total)

    constituent_pressures = np.array(
        [
            material_a.gas_constant_j_kg_k * material_a.temperature_k * rho_a,
            material_b.gas_constant_j_kg_k * material_b.temperature_k * rho_b,
        ]
    )
    return {
        "dx_m": dx,
        "partial_volumes_m3_per_m2": partial_volumes,
        "inventories_per_m2": inventories,
        "constituent_pressures_pa": constituent_pressures,
        "pressure_pa": pressure_pa,
        "velocity_m_s": velocity_m_s,
        "scope": __doc__,
        "qualification": False,
    }
