"""Audit whether an existing 3-D branch can be added to TI021 dense dose.

This intentionally reports a diagnostic lower bound only.  It never writes a
blended prediction because a scalar selected from observations is not a
physical branch-coupling law.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from degali.validation.thorney_ti021 import read_thorney_ti021_workbook


ROOT = Path(__file__).resolve().parents[1]


def _rows(path: Path) -> dict[str, dict[str, object]]:
    rows = json.loads(path.read_text(encoding="utf-8"))["sensor_rows"]
    result = {str(row["label"]): row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"duplicate sensor label in {path}")
    return result


def _mape(observed: np.ndarray, predicted: np.ndarray) -> float:
    return float(np.mean(np.abs(predicted / observed - 1.0)) * 100.0)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dense", type=Path, required=True)
    parser.add_argument("--resolved-3d", type=Path, required=True)
    parser.add_argument("--workbook", type=Path, default=ROOT / "ti21_input_ascii.xls")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--maximum-lambda", type=float, default=2.0)
    parser.add_argument("--grid-count", type=int, default=20_001)
    args = parser.parse_args()
    if args.maximum_lambda < 0.0 or args.grid_count < 2:
        raise ValueError("lambda span must be non-negative and grid-count >= 2")
    dense = _rows(args.dense.resolve())
    resolved = _rows(args.resolved_3d.resolve())
    labels = list(dense)
    if labels != list(resolved):
        raise ValueError("branch artifacts do not have identical ordered sensor labels")
    observed = np.asarray([dense[label]["observed_dose_vol_percent_s"] for label in labels], float)
    dense_dose = np.asarray([dense[label]["predicted_dose_vol_percent_s"] for label in labels], float)
    resolved_dose = np.asarray([resolved[label]["predicted_dose_vol_percent_s"] for label in labels], float)
    positive = observed > 0.0
    if not np.any(positive):
        raise ValueError("no positive observed doses")
    grid = np.linspace(0.0, args.maximum_lambda, args.grid_count)
    scores = np.asarray([_mape(observed[positive], dense_dose[positive] + lam * resolved_dose[positive]) for lam in grid])
    best = int(np.argmin(scores))
    dataset = read_thorney_ti021_workbook(args.workbook.resolve())
    heights = np.asarray([sensor.height_m for sensor in dataset.dose_sensors], float)
    if heights.size != len(labels):
        raise ValueError("workbook sensor count does not match artifacts")
    groups = []
    for height in sorted(set(heights)):
        use = positive & (heights == height)
        local_scores = np.asarray([
            _mape(observed[use], dense_dose[use] + lam * resolved_dose[use])
            for lam in grid
        ])
        local_best = int(np.argmin(local_scores))
        groups.append({
            "height_m": float(height), "positive_sensor_count": int(use.sum()),
            "dense_mape_percent": _mape(observed[use], dense_dose[use]),
            "resolved_3d_mape_percent": _mape(observed[use], resolved_dose[use]),
            "diagnostic_best_lambda": float(grid[local_best]),
            "diagnostic_best_mape_percent": float(local_scores[local_best]),
        })
    report = {
        "schema": "degali.ti021-dual-branch-residual-audit.v1",
        "scope": "diagnostic only; no observation-fitted branch is promoted",
        "dense_artifact": str(args.dense.resolve()),
        "resolved_3d_artifact": str(args.resolved_3d.resolve()),
        "sensor_count": len(labels), "positive_sensor_count": int(positive.sum()),
        "nonnegative_global_lambda_grid": [float(grid[0]), float(grid[-1]), int(grid.size)],
        "dense_mape_percent": _mape(observed[positive], dense_dose[positive]),
        "resolved_3d_mape_percent": _mape(observed[positive], resolved_dose[positive]),
        "diagnostic_global_best_lambda": float(grid[best]),
        "diagnostic_global_best_mape_percent": float(scores[best]),
        "endpoint_scores": [
            {"lambda": float(lam), "mape_percent": _mape(observed[positive], dense_dose[positive] + lam * resolved_dose[positive])}
            for lam in (0.0, .01, .02, .05, .1, .2, .5, 1.0)
            if lam <= args.maximum_lambda
        ],
        "height_groups": groups,
        "promotion_allowed": False,
        "reason": (
            "the optimum lambda is observation-derived; promotion requires a "
            "state-derived mass/species/momentum/energy branch split"
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: report[key] for key in (
        "dense_mape_percent", "resolved_3d_mape_percent",
        "diagnostic_global_best_lambda", "diagnostic_global_best_mape_percent",
    )}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
