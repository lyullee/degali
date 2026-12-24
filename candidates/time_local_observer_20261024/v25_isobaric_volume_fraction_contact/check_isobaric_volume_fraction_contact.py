"""Contact and pure-material acoustic limits for the isobaric candidate."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from isobaric_volume_fraction_contact import IsobaricContract, Material, advance_periodic, primitive, state_from_material_pressures

OUT = Path(__file__).with_name("isobaric_volume_fraction_contact_audit.json")
P0 = 101_325.0
CONTRACT = IsobaricContract((Material("dry_air_verification", 287., 718., 1000.),
                             Material("nh3_vapour_limit_verification", 488., 1693., -2000.)),
                            300., "verification_only_fixed_reference")


def advance_to(field, *, dx, cfl, end_s):
    state = np.asarray(field, float).copy(); elapsed = 0.; residual = np.zeros(4); alpha_change = 0.
    while elapsed < end_s:
        speed = max(abs(primitive(cell, CONTRACT)["velocity_m_s"]) + primitive(cell, CONTRACT)["maximum_material_sound_speed_m_s"] for cell in state)
        dt = min(cfl * dx / speed, end_s - elapsed)
        update = advance_periodic(state, dx_m=dx, dt_s=dt, contract=CONTRACT)
        state = update["field"]; residual += update["conserved_mass_momentum_energy_residual"]
        alpha_change += update["alpha_sum_change"]; elapsed += dt
    return state, residual, alpha_change


contacts = []
for velocity in (0., 15.):
    for right_temperature in (250., 200.):
        for cells in (40, 80, 160):
            initial = np.asarray([
                state_from_material_pressures(alpha_1=1. if i < cells // 2 else 0., pressure_pa=P0,
                                              temperatures_k=(300., right_temperature), velocity_m_s=velocity, contract=CONTRACT)
                for i in range(cells)
            ])
            final, residual, alpha_change = advance_to(initial, dx=1. / cells, cfl=.2, end_s=.0002)
            pressure = np.array([primitive(cell, CONTRACT)["pressure_pa"] for cell in final])
            normalized = residual / np.maximum(1., np.abs(initial[:, 1:].sum(axis=0)))
            defect = float(np.max(np.abs(pressure - P0)))
            assert np.max(np.abs(normalized)) < 1e-12 and abs(alpha_change) < 1e-12
            contacts.append({"velocity_m_s": velocity, "right_temperature_k": right_temperature, "cells": cells,
                             "maximum_pressure_defect_pa": defect,
                             "normalized_conserved_mass_momentum_energy_residual": normalized.tolist(),
                             "alpha_sum_change": alpha_change, "pressure_equilibrium_preserved": defect < 1e-6})

# This deliberately uses one pure material: it demonstrates ordinary acoustic
# conservation only, and does not validate alpha's missing compression closure.
acoustic = []; solutions = {}
for cells in (80, 160, 320):
    x = (np.arange(cells) + .5) / cells
    pressures = P0 + 500. * np.sin(2. * np.pi * x)
    initial = np.asarray([state_from_material_pressures(alpha_1=1., pressure_pa=float(p), temperatures_k=(300., 300.), velocity_m_s=0., contract=CONTRACT) for p in pressures])
    try:
        final, residual, alpha_change = advance_to(initial, dx=1. / cells, cfl=.35, end_s=.0001)
        final_pressure = np.array([primitive(cell, CONTRACT)["pressure_pa"] for cell in final])
        normalized = residual / np.maximum(1., np.abs(initial[:, 1:].sum(axis=0)))
        assert np.max(np.abs(normalized)) < 1e-12 and abs(alpha_change) < 1e-12
        solutions[cells] = final_pressure
        acoustic.append({"cells": cells, "status": "PASS", "pressure_amplitude_pa": float((final_pressure.max() - final_pressure.min()) / 2.),
                         "normalized_conserved_mass_momentum_energy_residual": normalized.tolist()})
    except ValueError as exc:
        # The incomplete conservative alpha update changes alpha even in a
        # compressed pure-material cell, creating zero-mass material volume.
        # Preserve the failure rather than clipping alpha or repairing mass.
        acoustic.append({"cells": cells, "status": "WITHHELD", "error": str(exc)})

report = {"scope": __doc__, "contract_sha256": CONTRACT.fingerprint, "contact_cases": contacts,
          "contact_pressure_equilibrium_passed": all(row["pressure_equilibrium_preserved"] for row in contacts),
          "acoustic_pure_material_cases": acoustic,
          "acoustic_grid_pressure_l1_differences_pa": (
              {"80_vs_restricted_160": float(np.mean(np.abs(solutions[80] - solutions[160].reshape(80, 2).mean(axis=1)))),
               "160_vs_restricted_320": float(np.mean(np.abs(solutions[160] - solutions[320].reshape(160, 2).mean(axis=1))))}
              if set(solutions) == {80, 160, 320} else None),
          "physical_validation": False, "qualification": False,
          "limitations": ["Contact-only two-material caloric ideal-gas closure; not a miscible NH3-air model",
                          "Alpha uses Rusanov scalar transport, not a validated nonconservative compression discretisation",
                          "No diffusion, viscosity, thermal conduction, gravity, entrainment, NH3 EOS/VLE/absorption, source handoff or receptor prediction",
                          "Passing contact does not qualify multi-material pressure-difference dynamics"]}
OUT.write_text(json.dumps(report, indent=2), encoding="utf-8")
print(json.dumps({"contact_pressure_equilibrium_passed": report["contact_pressure_equilibrium_passed"], "qualification": False}))
