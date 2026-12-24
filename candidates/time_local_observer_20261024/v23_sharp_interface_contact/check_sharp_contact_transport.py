"""Sharp-contact verification: exact translation, conservation and contact pressure.

This file deliberately tests only a prescribed, uniform-velocity two-material
ideal-gas contact.  It is not a validation of NH3 dispersion, an EOS handoff,
or a full finite-volume gas-dynamics step.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from sharp_contact_transport import IdealMaterial, translate_contact


OUT = Path(__file__).with_name("sharp_contact_transport_audit.json")
P0 = 101_325.0
REF_T = 300.0
AIR = IdealMaterial("dry_air_verification", 287.0, 718.0, 1_000.0, 300.0)


def totals(result: dict) -> np.ndarray:
    return result["inventories_per_m2"].sum(axis=0)


def expected_totals(a_extent: float, length: float, velocity: float, elapsed: float, a, b) -> np.ndarray:
    ma = a.density_at_pressure(P0) * a_extent
    mb = b.density_at_pressure(P0) * (length - a_extent)
    mass = ma + mb
    internal = ma * a.specific_internal_energy(REF_T) + mb * b.specific_internal_energy(REF_T)
    return np.array((ma, mb, mass * velocity, internal, internal + 0.5 * mass * velocity**2))


rows = []
for ammonia_temperature in (250.0, 200.0):
    ammonia = IdealMaterial("nh3_vapour_limit_verification", 488.0, 1_693.0, -2_000.0, ammonia_temperature)
    for cells, cfl in ((40, 0.37), (80, 0.63), (160, 0.91)):
        length = 10.0
        velocity = 5.0
        dx = length / cells
        elapsed = 17.0 * cfl * dx / velocity
        result = translate_contact(
            cells=cells,
            length_m=length,
            material_a=AIR,
            material_b=ammonia,
            initial_a_extent_m=4.1,
            pressure_pa=P0,
            velocity_m_s=velocity,
            elapsed_s=elapsed,
            reference_temperature_k=REF_T,
        )
        actual = totals(result)
        expected = expected_totals(4.1, length, velocity, elapsed, AIR, ammonia)
        residual = actual - expected
        normalized_residual = residual / np.maximum(1.0, np.abs(expected))
        pressure_error = float(np.max(np.abs(result["constituent_pressures_pa"] - P0)))
        assert np.max(np.abs(normalized_residual)) < 1e-12
        assert pressure_error < 1e-9
        assert np.allclose(result["partial_volumes_m3_per_m2"].sum(axis=1), result["dx_m"], rtol=0, atol=1e-12)
        rows.append(
            {
                "right_temperature_K": ammonia_temperature,
                "cells": cells,
                "CFL_equivalent": cfl,
                "component_momentum_internal_total_residual": residual.tolist(),
                "normalized_component_momentum_internal_total_residual": normalized_residual.tolist(),
                "maximum_constituent_pressure_defect_Pa": pressure_error,
            }
        )

# Exact stationary contact is a separate test: neither material volume nor any
# conserved inventory may change when the prescribed velocity is zero.
ammonia = IdealMaterial("nh3_vapour_limit_verification", 488.0, 1_693.0, -2_000.0, 200.0)
before = translate_contact(cells=80, length_m=10.0, material_a=AIR, material_b=ammonia,
                           initial_a_extent_m=4.1, pressure_pa=P0, velocity_m_s=0.0,
                           elapsed_s=0.0, reference_temperature_k=REF_T)
after = translate_contact(cells=80, length_m=10.0, material_a=AIR, material_b=ammonia,
                          initial_a_extent_m=4.1, pressure_pa=P0, velocity_m_s=0.0,
                          elapsed_s=100.0, reference_temperature_k=REF_T)
assert np.array_equal(before["partial_volumes_m3_per_m2"], after["partial_volumes_m3_per_m2"])
assert np.array_equal(before["inventories_per_m2"], after["inventories_per_m2"])

report = {
    "scope": __doc__,
    "moving_contact_cases": rows,
    "stationary_contact_bitwise_unchanged": True,
    "mechanical_pressure_equilibrium_preserved": True,
    "physical_validation": False,
    "qualification": False,
    "limitations": [
        "Exact prescribed uniform translation only; no pressure-face flux or acoustic waves",
        "Constituent subvolumes and temperatures are retained; no homogeneous-mixture EOS is used in contact cells",
        "No actual NH3 EOS, NH3-water VLE, absorption, entrainment, gravity or source handoff",
        "Not a concentration, arrival-time, receptor, dose or risk prediction method",
    ],
}
OUT.write_text(json.dumps(report, indent=2), encoding="utf-8")
print(json.dumps({"cases": len(rows), "stationary_contact": True, "qualification": False}))
