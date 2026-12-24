"""Geometry-resolved residual audit for the published TI021 dose sensors.

This is an observation-blind *diagnostic*: it groups a completed prediction
by published receiver geometry.  It neither alters the prediction nor derives
any model parameter from a receiver dose.  The output lets a later physical
candidate state precisely which spatial residual it is intended to address.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from degali.validation.thorney_ti021 import read_thorney_ti021_workbook


def _metric(rows: list[dict[str, float]]) -> dict[str, float | int]:
    observed = np.asarray([row["observed_dose_vol_percent_s"] for row in rows])
    predicted = np.asarray([row["predicted_dose_vol_percent_s"] for row in rows])
    relative = (predicted - observed) / observed
    return {
        "positive_sensor_count": int(observed.size),
        "dose_mape_percent": float(100.0 * np.mean(np.abs(relative))),
        "signed_relative_bias_percent": float(100.0 * np.mean(relative)),
        "median_prediction_to_observation_ratio": float(np.median(predicted / observed)),
    }


def _add_group(groups: dict[str, list[dict[str, float]]], key: str,
               row: dict[str, float]) -> None:
    groups.setdefault(key, []).append(row)


def audit(artifact_path: Path, workbook_path: Path) -> dict[str, object]:
    artifact = json.loads(artifact_path.read_text(encoding="utf-8"))
    dataset = read_thorney_ti021_workbook(workbook_path)
    prediction = {row["label"]: row for row in artifact["sensor_rows"]}
    angle = math.radians(float(artifact["wind_angle_deg"]))
    wind_unit = np.asarray((math.cos(angle), math.sin(angle)))
    crosswind_unit = np.asarray((-math.sin(angle), math.cos(angle)))
    centre = np.asarray((60.0, 320.0))
    wall_radius_m = float(artifact["wall_radius_m"])
    groups: dict[str, list[dict[str, float]]] = {}
    records: list[dict[str, float | str]] = []

    for index, sensor in enumerate(dataset.dose_sensors, start=1):
        label = f"TI021-S{index:03d}"
        observed = float(sensor.dose_percent_s)
        if observed <= 0.0:
            continue
        if label not in prediction:
            raise ValueError(f"prediction artifact lacks {label}")
        predicted = float(prediction[label]["predicted_dose_vol_percent_s"])
        xy = np.asarray((60.0 + sensor.local_y_m, 320.0 - sensor.local_x_m))
        offset = xy - centre
        radius = float(np.linalg.norm(offset))
        along = float(offset @ wind_unit)
        cross = float(offset @ crosswind_unit)
        row = {
            "observed_dose_vol_percent_s": observed,
            "predicted_dose_vol_percent_s": predicted,
        }
        height_group = f"height_{sensor.height_m:.1f}_m"
        _add_group(groups, height_group, row)
        if radius < wall_radius_m - 5.0:
            fence_group = "inside_fence_clearance_gt_5m"
        elif radius <= wall_radius_m + 5.0:
            fence_group = "wall_adjacent_band_plusminus_5m"
        else:
            fence_group = "outside_fence_clearance_gt_5m"
        _add_group(groups, fence_group, row)
        if along < -5.0:
            direction_group = "windward_of_fence_centre"
        elif along <= wall_radius_m + 5.0:
            direction_group = "fence_sector"
        else:
            direction_group = "lee_of_fence"
        _add_group(groups, direction_group, row)
        if direction_group == "lee_of_fence":
            _add_group(groups, f"lee_{height_group}", row)
            if abs(cross) <= wall_radius_m:
                _add_group(groups, "lee_centreline_halfwidth_50m", row)
            else:
                _add_group(groups, "lee_flank_outside_halfwidth_50m", row)
            if along < 150.0:
                _add_group(groups, "lee_distance_to_150m", row)
            elif along < 300.0:
                _add_group(groups, "lee_distance_150_to_300m", row)
            else:
                _add_group(groups, "lee_distance_300m_or_more", row)
        if radius < 75.0:
            radial_group = "source_radius_under_75m"
        elif radius < 150.0:
            radial_group = "source_radius_75_to_150m"
        elif radius < 300.0:
            radial_group = "source_radius_150_to_300m"
        else:
            radial_group = "source_radius_300m_or_more"
        _add_group(groups, radial_group, row)
        records.append({
            "label": label,
            "height_m": float(sensor.height_m),
            "radius_from_fence_centre_m": radius,
            "wind_along_fence_centre_m": along,
            "wind_cross_fence_centre_m": cross,
            "fence_group": fence_group,
            "direction_group": direction_group,
            "radial_group": radial_group,
            **row,
            "relative_error_percent": 100.0 * (predicted - observed) / observed,
        })

    return {
        "schema": "degali.ti021.geometry-residual-audit.v1",
        "purpose": (
            "observation-blind grouping of a fixed completed prediction; "
            "not a fitted correction or candidate score"
        ),
        "prediction_artifact": str(artifact_path.resolve()),
        "prediction_artifact_sha256": artifact.get("implementation_sha256"),
        "workbook_path": str(workbook_path.resolve()),
        "workbook_sha256": dataset.workbook_sha256,
        "wind_angle_deg_solver_coordinates": float(artifact["wind_angle_deg"]),
        "fence_centre_solver_coordinates_m": centre.tolist(),
        "wall_radius_m": wall_radius_m,
        "all_positive_sensors": _metric([
            {"observed_dose_vol_percent_s": float(record["observed_dose_vol_percent_s"]),
             "predicted_dose_vol_percent_s": float(record["predicted_dose_vol_percent_s"])}
            for record in records
        ]),
        "groups": {key: _metric(value) for key, value in sorted(groups.items())},
        "sensor_records": records,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prediction", type=Path, required=True)
    parser.add_argument(
        "--workbook", type=Path,
        default=ROOT / "ti21_input_ascii.xls",
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.prediction, args.workbook)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result["all_positive_sensors"], indent=2))


if __name__ == "__main__":
    main()
