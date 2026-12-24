"""Measure property/trajectory parity and elapsed time against immutable v1."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
V1 = HERE.parent / "nh3_droplet_coolprop_20261025"
for path in (HERE, V1):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from nh3_droplet_coolprop import AmbientDryAir, CoolPropNH3, CoolPropNH3DryAirDroplet
from nh3_droplet_coolprop_fast import AbstractStateNH3Saturation, FastCoolPropNH3DryAirDroplet


def elapsed(callable_):
    start = time.perf_counter()
    result = callable_()
    return result, time.perf_counter() - start


def main() -> None:
    temperatures = (200.0, 210.0, 220.0, 230.0)
    backend = AbstractStateNH3Saturation()
    property_rows = []
    for t in temperatures:
        reference = CoolPropNH3.saturation(t)
        candidate = backend.saturation(t)
        property_rows.append({"temperature_K": t, "max_abs_difference": max(abs(getattr(reference, k) - getattr(candidate, k)) for k in (
            "pressure_Pa", "liquid_density_kg_m3", "liquid_enthalpy_J_kg", "vapour_enthalpy_J_kg", "liquid_cp_J_kg_K"))})
    ambient = AmbientDryAir(temperature_K=300.0, pressure_Pa=101325.0)
    reference, reference_elapsed = elapsed(lambda: CoolPropNH3DryAirDroplet(ambient, initial_temperature_K=220.0, initial_diameter_m=1e-3).run(until_s=.18, dt_s=.001))
    candidate, candidate_elapsed = elapsed(lambda: FastCoolPropNH3DryAirDroplet(ambient, initial_temperature_K=220.0, initial_diameter_m=1e-3).run(until_s=.18, dt_s=.001))
    names = ("liquid_mass_kg", "temperature_K", "vapour_mass_kg", "vapour_energy_J", "ambient_heat_J", "time_s")
    output = {
        "status": "PERFORMANCE_BACKEND_PARITY_AUDIT_NOT_WET_AIR_OR_FIELD_VALIDATION",
        "scope": {"immutable_v1_modified": False, "reference_state_mutated": False, "root_tolerance_changed": False,
                  "wet_air": "WITHHELD", "Stefan_correction": "v1 equation retained; no independent closure claim"},
        "property_grid": property_rows,
        "trajectory": {"until_s": .18, "dt_s": .001, "max_abs_final_difference": max(abs(reference["final"][x] - candidate["final"][x]) for x in names),
                       "reference_energy_residual_J": reference["energy_residual_J"], "candidate_energy_residual_J": candidate["energy_residual_J"]},
        "elapsed_s": {"v1": reference_elapsed, "abstract_state_candidate": candidate_elapsed,
                      "ratio_candidate_over_v1": candidate_elapsed / reference_elapsed if reference_elapsed else None},
    }
    out = HERE / "backend_audit_local_0p18s.json"
    if out.exists():
        raise FileExistsError(out)
    out.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
