"""Run the conservative TI021 blocked-face over-wall/wake candidate.

The candidate intentionally does not fit any sensor value.  It takes only
the material represented by a finite-wall blocked face, partitions it by the
resolved cloud-depth-to-wall-height ratio, and advances the two resulting
conserved states with the existing over-wall and reattached carriers.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

from score_ti021_dense_layer_hybrid import run


ROOT = Path(__file__).resolve().parents[1]
BASELINE = ROOT / "outputs/ti021-elevated-sweep-2026-10-19/trans02.json"
OUTPUT = ROOT / "outputs/ti021-blocked-face-overwall-wake-2026-10-26.json"


def main() -> None:
    baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
    accepted = set(inspect.signature(run).parameters)
    parameters = {key: value for key, value in baseline.items() if key in accepted}
    parameters.update(
        {
            # The branch is driven by the finite-wall flux deficit, not the
            # inventory lingering in cells adjacent to a wall.
            "wall_impulse_elevated_capture_mode": "blocked_face_flux",
            "wall_impulse_elevated_state_mode": "conserved",
            "wall_impulse_elevated_conserved_fraction": 1.0,
            # The below-wall share is the separated wake; its geometry is
            # computed in the solver, so this enables its conservative state
            # rather than acting as a fitted split coefficient.
            "wall_impulse_reattached_fraction": 1.0,
            "wall_impulse_elevated_conserved_center_mode": "impact_head",
            # Disable the non-material vertical marker path for this test.
            "wall_flux_elevated_transfer_fraction": 0.0,
            "initial_elevated_species_fraction": 0.0,
        }
    )
    run(OUTPUT, **parameters)
    result = json.loads(OUTPUT.read_text(encoding="utf-8"))
    print(
        json.dumps(
            {
                "output": str(OUTPUT),
                "dose_mape_percent": result["dose_mape_percent"],
                "runtime_s": result["prediction_runtime_s"],
                "blocked_face_captured_kg": result["diagnostics"].get(
                    "wall_impulse_blocked_face_captured_total_kg"
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
