"""Run a no-fit TI021 obstacle-TKE candidate against a fixed baseline.

The initial TKE comes from the published 10 m sonic turbulence intensities,
not gas receivers.  The candidate replaces the baseline's spatially uniform
horizontal diffusivity with a wall-production, one-equation TKE diffusivity.
"""

from __future__ import annotations

import argparse
import inspect
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from degali.addons.obstacle_tke import ObstacleOneEquationTKE
from degali.validation.thorney_ti021 import read_thorney_ti021_workbook
from tools.run_ti021_measured_wind_candidate import _group_metrics
from tools.score_ti021_dense_layer_hybrid import run


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--baseline", type=Path,
        default=ROOT / "outputs" / "ti021-elevated-sweep-2026-10-19" / "trans02.json",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    baseline = json.loads(args.baseline.read_text(encoding="utf-8"))
    ambient_tke = ObstacleOneEquationTKE.ambient_tke_from_intensities(
        reference_speed_m_s=3.4,
        streamwise_intensity=0.157,
        crosswind_intensity=0.101,
        vertical_intensity=0.080,
    )
    accepted = inspect.signature(run).parameters
    params = {key: value for key, value in baseline.items() if key in accepted}
    params.update(
        h=baseline["horizontal_cell_size_m"],
        dt=baseline["max_dt_s"],
        source_dt=baseline["source_time_step_s"],
        entrainment=baseline["dense_entrainment_model"],
        # Replace, rather than stack on, the uniform empirical diffusivity.
        horizontal_diffusivity_m2_s=0.0,
        horizontal_diffusion_respect_walls=True,
        obstacle_tke_enabled=True,
        obstacle_tke_ambient_m2_s2=ambient_tke,
        obstacle_tke_mixing_length_m=0.2 * baseline["wall_height_m"],
        obstacle_tke_wall_production_coefficient=1.0,
        obstacle_tke_shear_production_coefficient=1.0,
        obstacle_tke_dissipation_coefficient=0.16431676725154984,
        obstacle_tke_turbulent_schmidt_number=0.7,
        obstacle_tke_maximum_diffusivity_m2_s=2.5,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    configuration_path = args.output.with_suffix(".configuration.json")
    configuration_path.write_text(json.dumps(params, indent=2), encoding="utf-8")

    started = time.perf_counter()
    result = run(args.output, **params)
    observed = np.asarray([
        row["observed_dose_vol_percent_s"] for row in baseline["sensor_rows"]
    ])
    previous = np.asarray([
        row["predicted_dose_vol_percent_s"] for row in baseline["sensor_rows"]
    ])
    candidate = np.asarray([
        row["predicted_dose_vol_percent_s"] for row in result["sensor_rows"]
    ])
    positive = observed > 0.0
    dataset = read_thorney_ti021_workbook(ROOT / "ti21_input_ascii.xls")
    old_groups = _group_metrics(previous, observed, dataset.dose_sensors)
    new_groups = _group_metrics(candidate, observed, dataset.dose_sensors)
    comparison = {
        name: {
            "baseline_mape_percent": old_groups[name]["mape_percent"],
            "candidate_mape_percent": new_groups[name]["mape_percent"],
            "delta_percentage_points": (
                new_groups[name]["mape_percent"] - old_groups[name]["mape_percent"]
            ),
            "nondegraded": (
                new_groups[name]["mape_percent"] <= old_groups[name]["mape_percent"]
                + 1.0e-12
            ),
            "positive_count": new_groups[name]["positive_count"],
        }
        for name in old_groups
    }
    baseline_mape = float(100.0 * np.mean(np.abs(previous[positive] / observed[positive] - 1.0)))
    candidate_mape = float(100.0 * np.mean(np.abs(candidate[positive] / observed[positive] - 1.0)))
    diagnostics = result["diagnostics"]
    conservation_ok = bool(
        diagnostics["maximum_relative_species_mass_residual"] <= 1.0e-8
        and abs(diagnostics["mixture_mass_residual_kg"]) <= 1.0e-6
        and diagnostics["momentum_conservation_gate"] is True
    )
    result["paired_baseline"] = {
        "source": str(args.baseline.resolve()),
        "baseline_all_positive_mape_percent": baseline_mape,
        "candidate_all_positive_mape_percent": candidate_mape,
        "delta_percentage_points": candidate_mape - baseline_mape,
        "group_comparison": comparison,
        "conservation_gate_passed": conservation_ok,
        "promotion_allowed": bool(
            candidate_mape < baseline_mape
            and all(item["nondegraded"] for item in comparison.values())
            and conservation_ok
        ),
        "target_10_percent_reached": candidate_mape <= 10.0,
        "configuration_path": str(configuration_path.resolve()),
    }
    result["candidate_basis"] = (
        "TI021 10 m sonic turbulence intensities; wall-height-derived mixing "
        "length; no gas receiver values used in the closure"
    )
    result["runtime_with_audit_s"] = time.perf_counter() - started
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(result["paired_baseline"], indent=2))


if __name__ == "__main__":
    main()
