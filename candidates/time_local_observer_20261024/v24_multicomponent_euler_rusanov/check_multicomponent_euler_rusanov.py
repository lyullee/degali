"""Verification limits of the conservative multi-species Euler Rusanov baseline."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from multicomponent_euler_rusanov import (
    LawContract,
    SpeciesLaw,
    advance_periodic,
    primitive,
    state_from_primitive,
)


OUT = Path(__file__).with_name("multicomponent_euler_rusanov_audit.json")
P0 = 101_325.0
CONTRACT = LawContract(
    (
        SpeciesLaw("dry_air_verification", 287.0, 718.0, 1_000.0),
        SpeciesLaw("nh3_vapour_limit_verification", 488.0, 1_693.0, -2_000.0),
    ),
    300.0,
    "verification_only_fixed_reference",
)


def run(field, *, dx, cfl, end_s):
    state = np.asarray(field, dtype=float).copy()
    elapsed = 0.0
    total_residual = np.zeros(state.shape[1])
    while elapsed < end_s:
        speed = max(primitive(cell, CONTRACT)["sound_speed_m_s"] + abs(primitive(cell, CONTRACT)["velocity_m_s"]) for cell in state)
        dt = min(cfl * dx / speed, end_s - elapsed)
        step = advance_periodic(state, dx_m=dx, dt_s=dt, contract=CONTRACT)
        state = step["field"]
        total_residual += step["periodic_global_conservation_residual"]
        elapsed += dt
    pressure = np.array([primitive(cell, CONTRACT)["pressure_pa"] for cell in state])
    return state, pressure, total_residual


def contact_field(cells, *, right_temperature_k, velocity_m_s):
    dx = 1.0 / cells
    rows = []
    for index in range(cells):
        if index < cells // 2:
            rho = P0 / (287.0 * 300.0)
            rows.append(state_from_primitive([rho, 0.0], velocity_m_s=velocity_m_s, temperature_k=300.0, contract=CONTRACT))
        else:
            rho = P0 / (488.0 * right_temperature_k)
            rows.append(state_from_primitive([0.0, rho], velocity_m_s=velocity_m_s, temperature_k=right_temperature_k, contract=CONTRACT))
    return np.asarray(rows), dx


uniform = np.tile(state_from_primitive([0.9, 0.1], velocity_m_s=-12.0, temperature_k=310.0, contract=CONTRACT), (64, 1))
uniform_after, uniform_pressure, uniform_residual = run(uniform, dx=1.0 / 64, cfl=0.55, end_s=0.02)
assert np.array_equal(uniform, uniform_after)

contacts = []
for velocity in (0.0, 15.0):
    for temperature in (250.0, 200.0):
        for cells in (40, 80, 160):
            initial, dx = contact_field(cells, right_temperature_k=temperature, velocity_m_s=velocity)
            # Short, deliberately pre-shock diagnostic window: sufficient to
            # expose the contact defect without turning this test into a CFD run.
            final, pressure, residual = run(initial, dx=dx, cfl=0.2, end_s=0.0002)
            defect = float(np.max(np.abs(pressure - P0)))
            normalized_residual = residual / np.maximum(1.0, np.abs(initial.sum(axis=0)))
            assert np.max(np.abs(normalized_residual)) < 1e-12
            contacts.append(
                {
                    "velocity_m_s": velocity,
                    "right_temperature_k": temperature,
                    "cells": cells,
                    "maximum_pressure_defect_pa": defect,
                    "normalized_pressure_defect": defect / P0,
                    "global_conservation_residual": residual.tolist(),
                    "normalized_global_conservation_residual": normalized_residual.tolist(),
                    "pressure_equilibrium_preserved": defect < 1e-6,
                }
            )

# Small periodic acoustic perturbation at one composition.  It is only a
# stability/conservation exercise; grid/time variation is recorded, not fitted
# to a field result.
acoustic = []
solutions = {}
for cells in (80, 160, 320):
    x = (np.arange(cells) + 0.5) / cells
    pressures = P0 + 500.0 * np.sin(2.0 * np.pi * x)
    field = np.asarray(
        [state_from_primitive([0.95 * p / (300.0 * (0.95 * 287.0 + 0.05 * 488.0)), 0.05 * p / (300.0 * (0.95 * 287.0 + 0.05 * 488.0))], velocity_m_s=0.0, temperature_k=300.0, contract=CONTRACT) for p in pressures]
    )
    final, pressure, residual = run(field, dx=1.0 / cells, cfl=0.35, end_s=0.0001)
    normalized_residual = residual / np.maximum(1.0, np.abs(field.sum(axis=0)))
    assert np.max(np.abs(normalized_residual)) < 1e-12
    solutions[cells] = pressure
    acoustic.append(
        {
            "cells": cells,
            "pressure_amplitude_pa": float((pressure.max() - pressure.min()) / 2.0),
            "global_conservation_residual": residual.tolist(),
            "normalized_global_conservation_residual": normalized_residual.tolist(),
            "minimum_temperature_k": float(min(primitive(cell, CONTRACT)["temperature_k"] for cell in final)),
        }
    )
grid_differences = {
    "80_vs_restricted_160_pressure_l1_pa": float(np.mean(np.abs(solutions[80] - solutions[160].reshape(80, 2).mean(axis=1)))),
    "160_vs_restricted_320_pressure_l1_pa": float(np.mean(np.abs(solutions[160] - solutions[320].reshape(160, 2).mean(axis=1)))),
}

report = {
    "scope": __doc__,
    "contract_sha256": CONTRACT.fingerprint,
    "uniform_moving_state_bitwise_unchanged": True,
    "uniform_global_conservation_residual": uniform_residual.tolist(),
    "contact_cases": contacts,
    "contact_pressure_equilibrium_passed": all(row["pressure_equilibrium_preserved"] for row in contacts),
    "acoustic_periodic_cases": acoustic,
    "acoustic_grid_pressure_l1_differences_pa": grid_differences,
    "physical_validation": False,
    "qualification": False,
    "limitations": [
        "Rusanov numerical diffusion intentionally retained; material-contact pressure defects are expected and recorded",
        "Ideal-gas verification laws only; no actual NH3 EOS, VLE, absorption or dense-gas property validation",
        "Periodic 1-D test only; no boundary solution, gravity, entrainment, terrain/obstacles or source handoff",
        "No concentration, arrival-time, receptor, dose or risk output",
    ],
}
OUT.write_text(json.dumps(report, indent=2), encoding="utf-8")
print(json.dumps({"contact_pressure_equilibrium_passed": report["contact_pressure_equilibrium_passed"], "acoustic_cases": len(acoustic), "qualification": False}))
