"""Score a no-fit TI021 inner/outer scalar handoff path.

The resolved inner run exports the actual R12 species flux at x=130 m.  The
outer finite-volume scalar solver receives that flux at its inlet; it does not
turn a signed carrier-air anomaly into a dense-gas parcel.  Inner receptors
remain evaluated from the saved resolved traces, while downstream receptors
are evaluated from this independent outer solve.

This is an evidence-producing candidate, not a promoted facility model: its
outer carrier flow is potential flow and therefore lacks separated wake and
buoyancy feedback.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from degali.addons.fast_obstacle_transport_3d import (
    FastObstacleReceptor3D,
    FastObstacleTransport3DConfig,
    solve_fast_obstacle_transport_3d,
)
from degali.addons.hdf5_dense_layer_interface import Hdf5SpeciesFluxInletSource
from degali.addons.semi_fv_obstacle import SourceRateSchedule
from degali.validation.thorney_ti021 import read_thorney_ti021_workbook


ROOT = Path(__file__).resolve().parents[1]
R_GAS_J_MOL_K = 8.31446261815324
R12_MOLAR_MASS_KG_MOL = 0.120913
AMBIENT_TEMPERATURE_K = 291.15
AMBIENT_PRESSURE_PA = 100_500.0
OUTER_ORIGIN_Q_M = 320.0
INNER_HANDOFF_SOLVER_X_M = 130.0


def _dose_vol_percent_s(trace_kg_m3: np.ndarray, time_s: np.ndarray) -> float:
    molar_density = AMBIENT_PRESSURE_PA / (R_GAS_J_MOL_K * AMBIENT_TEMPERATURE_K)
    return float(
        np.trapezoid(np.asarray(trace_kg_m3, dtype=float), time_s)
        * 100.0 / (R12_MOLAR_MASS_KG_MOL * molar_density)
    )


def run(
    output: Path,
    *,
    handoff_path: Path,
    inner_trace_path: Path,
    cell_size_m: float = 5.0,
    time_step_s: float = 0.1,
    diffusivity_m2_s: float = 1.0,
) -> dict[str, object]:
    """Run the fixed 600-s scalar continuation and score cumulative dose."""

    handoff_path = handoff_path.resolve()
    inner_trace_path = inner_trace_path.resolve()
    if not handoff_path.is_file() or not inner_trace_path.is_file():
        raise FileNotFoundError("handoff and inner trace files must both exist")
    if cell_size_m <= 0.0 or time_step_s <= 0.0 or diffusivity_m2_s < 0.0:
        raise ValueError("invalid finite-volume spacing, time step, or diffusivity")
    dataset = read_thorney_ti021_workbook(ROOT / "ti21_input_ascii.xls")
    observed = np.asarray([item.dose_percent_s for item in dataset.dose_sensors])
    labels = [f"TI021-S{index + 1:03d}" for index in range(len(dataset.dose_sensors))]
    outer_x = np.asarray([
        60.0 + item.local_y_m - INNER_HANDOFF_SOLVER_X_M
        for item in dataset.dose_sensors
    ])
    outer_mask = outer_x >= 0.0
    q = np.asarray([-item.local_x_m for item in dataset.dose_sensors])
    height = np.asarray([item.height_m for item in dataset.dose_sensors])

    outer_length_x_m = 440.0
    outer_length_q_m = 640.0
    outer_height_m = 40.0
    cells = tuple(int(round(value / cell_size_m)) for value in (
        outer_length_x_m, outer_length_q_m, outer_height_m,
    ))
    if not all(np.isclose(count * cell_size_m, length) for count, length in zip(
            cells, (outer_length_x_m, outer_length_q_m, outer_height_m))):
        raise ValueError("cell_size_m must divide the fixed outer dimensions")
    target_z_edges = np.linspace(0.0, outer_height_m, cells[2] + 1)
    target_y_edges = np.linspace(-OUTER_ORIGIN_Q_M, OUTER_ORIGIN_Q_M, cells[1] + 1)
    inner = np.load(inner_trace_path)
    inner_labels = [str(value) for value in inner["labels"]]
    inner_traces = {
        label: inner["concentration_kg_m3"][index]
        for index, label in enumerate(inner_labels)
    }
    inner_time = np.asarray(inner["time_s"], dtype=float)
    inner_set = set(inner_labels)
    expected_inner = {label for label, is_outer in zip(labels, outer_mask) if not is_outer}
    if not expected_inner <= inner_set:
        raise ValueError("inner trace file does not cover every pre-handoff sensor")

    receptors = tuple(
        FastObstacleReceptor3D(
            labels[index],
            (float(outer_x[index]), float(q[index] + OUTER_ORIGIN_Q_M), float(height[index])),
        )
        for index in np.flatnonzero(outer_mask)
    )
    config = FastObstacleTransport3DConfig(
        domain_m=(outer_length_x_m, outer_length_q_m, outer_height_m),
        cells=cells,
        duration_s=600.0,
        time_step_s=time_step_s,
        wind_speed_m_s=3.4,
        diffusivity_m2_s=diffusivity_m2_s,
        source_schedule=SourceRateSchedule(
            time_s=(0.0, 600.0), rate_kg_s=(0.0, 0.0),
            source_id="TI021 species-flux handoff only",
        ),
        source_position_m=(2.5, OUTER_ORIGIN_Q_M, 2.5),
        source_sigma_m=cell_size_m,
        store_fields=False,
    )
    with Hdf5SpeciesFluxInletSource(
        handoff_path,
        target_z_edges_m=target_z_edges,
        target_y_edges_m=target_y_edges,
    ) as source:
        def inlet_flux_callback(start, dt, _u_face, _concentration, _solid):
            return source(start, dt, cells[2], cells[1], cell_size_m, cell_size_m)

        started = time.perf_counter()
        result = solve_fast_obstacle_transport_3d(
            config,
            receptors=receptors,
            interface_inlet_flux_callback=inlet_flux_callback,
        )
        runtime_s = time.perf_counter() - started
        injected_from_interface_kg = float(source.integrated_species_mass_kg)
        omitted_from_interface_kg = float(source.omitted_species_mass_kg)

    predicted = np.zeros_like(observed)
    route: list[str] = []
    for index, label in enumerate(labels):
        if outer_mask[index]:
            predicted[index] = _dose_vol_percent_s(
                result.receptor_traces_kg_m3[label], result.time_s,
            )
            route.append("outer_scalar_species_flux")
        else:
            predicted[index] = _dose_vol_percent_s(inner_traces[label], inner_time)
            route.append("resolved_inner_trace")
    positive = observed > 0.0
    mape = float(np.mean(np.abs(predicted[positive] / observed[positive] - 1.0)) * 100.0)
    ledger_difference = float(result.injected_mass_kg[-1] - injected_from_interface_kg)
    report: dict[str, object] = {
        "schema": "degali.ti021-species-flux-outer-3d.v1",
        "status": "experimental_physical_interface_candidate",
        "quantitative_prediction_allowed": False,
        "duration_s": 600.0,
        "dose_mape_percent": mape,
        "dose_mae_vol_percent_s": float(np.mean(np.abs(predicted[positive] - observed[positive]))),
        "normalized_mean_bias": float(np.sum(predicted[positive] - observed[positive]) / np.sum(observed[positive])),
        "positive_observed_sensor_count": int(np.count_nonzero(positive)),
        "inner_sensor_count": int(np.count_nonzero(~outer_mask)),
        "outer_sensor_count": int(np.count_nonzero(outer_mask)),
        "runtime_s": runtime_s,
        "outer_cells": list(cells),
        "outer_cell_size_m": [cell_size_m] * 3,
        "outer_time_step_s": float(result.diagnostics["time_step_s"]),
        "outer_diffusivity_m2_s": diffusivity_m2_s,
        "interface_species_mass_kg": injected_from_interface_kg,
        "interface_omitted_species_mass_kg": omitted_from_interface_kg,
        "outer_injected_mass_kg": float(result.injected_mass_kg[-1]),
        "interface_to_outer_mass_ledger_difference_kg": ledger_difference,
        "outer_maximum_mass_residual_kg": result.maximum_mass_residual_kg,
        "observation_values_used_to_configure_run": [],
        "warnings": [
            "outer potential flow omits separated wake, turbulence and buoyancy feedback",
            "the scalar receiver transports R12 species only; it is not a dense-layer parcel receiver",
            "this MAPE is an experimental candidate score, not a promotion result",
        ],
        "sensor_rows": [
            {
                "label": label,
                "route": route[index],
                "observed_dose_vol_percent_s": float(observed[index]),
                "predicted_dose_vol_percent_s": float(predicted[index]),
            }
            for index, label in enumerate(labels)
        ],
        "diagnostics": result.diagnostics,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--handoff", type=Path, required=True)
    parser.add_argument("--inner-traces", type=Path, required=True)
    parser.add_argument("--cell-size-m", type=float, default=5.0)
    parser.add_argument("--time-step-s", type=float, default=0.1)
    parser.add_argument("--diffusivity-m2-s", type=float, default=1.0)
    args = parser.parse_args()
    report = run(
        args.output,
        handoff_path=args.handoff,
        inner_trace_path=args.inner_traces,
        cell_size_m=args.cell_size_m,
        time_step_s=args.time_step_s,
        diffusivity_m2_s=args.diffusivity_m2_s,
    )
    print(json.dumps({key: value for key, value in report.items() if key not in {"sensor_rows", "diagnostics"}}, indent=2))


if __name__ == "__main__":
    main()
