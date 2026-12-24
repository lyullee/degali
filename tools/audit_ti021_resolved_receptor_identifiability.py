"""Bound what a completed resolved TI021 grid can represent at its receptors.

This is deliberately a post-run diagnostic.  It never changes the source,
transport, or observation operator.  Identical sampled concentration histories
form an equivalence class: no global source scale or physically shared cell
state can give two such sensors different predictions.  Allowing one optimal
non-negative scale *per class* is therefore an intentionally optimistic lower
bound, not a promoted score.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from degali.validation.thorney_ti021 import read_thorney_ti021_workbook


ROOT = Path(__file__).resolve().parents[1]


def _mape(predicted: np.ndarray, observed: np.ndarray) -> float:
    return float(np.mean(np.abs(predicted / observed - 1.0)) * 100.0)


def _best_scale(predicted: np.ndarray, observed: np.ndarray) -> tuple[float, float]:
    ratio = predicted / observed
    nonzero = ratio > 1.0e-30
    if not np.any(nonzero):
        return 0.0, 100.0
    # The diagnostic must not manufacture a lower bound by clipping a large
    # but finite source-scale ratio.  It is still only an audit scale, never
    # a solver input; derive a finite bracket from this class's own ratios.
    upper = 2.0 / float(np.min(ratio[nonzero]))
    result = minimize_scalar(
        lambda scale: float(np.mean(np.abs(scale * ratio - 1.0))),
        bounds=(0.0, upper), method="bounded",
        options={"xatol": 1.0e-12},
    )
    if not result.success:
        raise RuntimeError(f"scale bound failed: {result.message}")
    return float(result.x), float(result.fun * 100.0)


def audit(directory: Path, output: Path) -> dict[str, object]:
    directory = directory.resolve()
    trace_path = directory / "ti021-inner-receptor-traces.npz"
    if not trace_path.is_file():
        raise FileNotFoundError(trace_path)
    traces = np.load(trace_path, allow_pickle=False)
    labels = [str(value) for value in traces["labels"]]
    values = np.asarray(traces["concentration_vol_percent"], dtype=float)
    time_s = np.asarray(traces["time_s"], dtype=float)
    if values.ndim != 2 or values.shape[0] != len(labels):
        raise ValueError("invalid receptor concentration history")
    predicted = np.trapezoid(values, time_s, axis=1)
    dataset = read_thorney_ti021_workbook(ROOT / "ti21_input_ascii.xls")
    observed_by_label = {
        f"TI021-S{index + 1:03d}": float(sensor.dose_percent_s)
        for index, sensor in enumerate(dataset.dose_sensors)
    }
    observed = np.asarray([observed_by_label[label] for label in labels])
    positive = observed > 0.0
    if not np.any(positive):
        raise ValueError("local audit requires at least one positive-dose sensor")

    # The solver's receptor history, rounded solely to remove binary storage
    # noise, identifies all sensors indistinguishable to its current grid and
    # sampling operator.
    classes: dict[str, list[int]] = {}
    for index, history in enumerate(values):
        if not positive[index]:
            continue
        token = hashlib.sha256(np.round(history, 12).tobytes()).hexdigest()
        classes.setdefault(token, []).append(index)
    class_prediction = predicted.copy()
    class_rows = []
    for members in classes.values():
        member = np.asarray(members, dtype=int)
        scale, local_mape = _best_scale(predicted[member], observed[member])
        class_prediction[member] *= scale
        class_rows.append({
            "sensor_labels": [labels[index] for index in members],
            "sensor_count": int(member.size),
            "shared_unscaled_dose_vol_percent_s": float(predicted[member[0]]),
            "observed_dose_range_vol_percent_s": [
                float(np.min(observed[member])), float(np.max(observed[member])),
            ],
            "diagnostic_shared_scale": scale,
            "diagnostic_class_mape_percent": local_mape,
        })
    global_scale, global_scale_mape = _best_scale(
        predicted[positive], observed[positive]
    )
    result: dict[str, object] = {
        "schema": "degali.ti021-resolved-receptor-identifiability-audit.v1",
        "status": "diagnostic_bound_not_a_model_or_calibration",
        "run_directory": str(directory),
        "trace_sha256": hashlib.sha256(trace_path.read_bytes()).hexdigest(),
        "sensor_count": len(labels),
        "positive_sensor_count": int(np.count_nonzero(positive)),
        "unscaled_dose_mape_percent": _mape(predicted[positive], observed[positive]),
        "diagnostic_one_global_scale": global_scale,
        "diagnostic_one_global_scale_mape_percent": global_scale_mape,
        "identical_history_class_count": len(classes),
        "largest_identical_history_class_size": max(len(item) for item in classes.values()),
        "diagnostic_one_shared_scale_per_identical_history_class_mape_percent": _mape(
            class_prediction[positive], observed[positive]
        ),
        "target_10_percent_still_impossible_under_class_bound": bool(
            _mape(class_prediction[positive], observed[positive]) > 10.0
        ),
        "contract": (
            "Each class is allowed its own observation-derived diagnostic scale only "
            "to establish a best-case representability bound. It is not written back "
            "to any solver parameter or prediction."
        ),
        "classes": sorted(class_rows, key=lambda row: (-row["sensor_count"], row["sensor_labels"])),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({key: value for key, value in result.items() if key != "classes"}, indent=2))
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    audit(args.directory, args.output)


if __name__ == "__main__":
    main()
