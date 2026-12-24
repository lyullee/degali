"""Execute causal-prefix, mass-ledger, constant-rate and refinement checks."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from time_local_observer import Config, PiecewiseSource, RateSegment, Receptor, run_snapshots

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "results_v2.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def schedule_a() -> PiecewiseSource:
    return PiecewiseSource((RateSegment(0.0, 60.0, 1.0),))


def schedule_b() -> PiecewiseSource:
    # Identical to A before t=30 s; only future emission is changed.
    return PiecewiseSource((RateSegment(0.0, 30.0, 1.0), RateSegment(30.0, 60.0, 4.0)))


def snapshot_clock(step_s: float, end_s: float = 80.0) -> list[float]:
    return [round(i * step_s, 10) for i in range(int(round(end_s / step_s)) + 1)]


def compare_prefix(a: dict, b: dict, *, cutoff_s: float) -> dict:
    pairs = []
    for ar, br in zip(a["snapshots"], b["snapshots"], strict=True):
        if ar["time_s"] >= cutoff_s:
            continue
        for receptor, av in ar["concentration_kg_m3"].items():
            bv = br["concentration_kg_m3"][receptor]
            pairs.append(abs(av - bv))
    return {"cutoff_exclusive_s": cutoff_s, "samples": len(pairs),
            "max_absolute_difference_kg_m3": max(pairs, default=0.0),
            "prefix_invariant": max(pairs, default=0.0) == 0.0}


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(OUTPUT)
    receptors = tuple(Receptor(f"R{x:g}", x) for x in (3.0, 5.0, 10.0, 20.0))
    common = dict(transport_dt_s=0.25, end_s=80.0)
    causal_cfg = Config(release_dt_s=0.5, **common)
    clock = snapshot_clock(0.25)
    a = run_snapshots(schedule_a(), causal_cfg, receptors, clock)
    b = run_snapshots(schedule_b(), causal_cfg, receptors, clock)
    prefix = compare_prefix(a, b, cutoff_s=30.0)

    # Constant source reference is a strictly finer release discretisation of
    # the same stated surrogate, not an external physical reference solution.
    constants = []
    for release_dt in (1.0, 0.5, 0.25, 0.125):
        cfg = Config(release_dt_s=release_dt, transport_dt_s=0.125, end_s=60.0)
        result = run_snapshots(schedule_a(), cfg, receptors, [30.0, 60.0])
        constants.append({"release_dt_s": release_dt, "at_30_s_kg_m3": result["snapshots"][0]["concentration_kg_m3"],
                          "ledger_at_60_s": result["snapshots"][1]["ledger"]})
    reference = constants[-1]["at_30_s_kg_m3"]
    for row in constants:
        row["max_abs_difference_from_0p125_s_reference_kg_m3"] = max(
            abs(value - reference[name]) for name, value in row["at_30_s_kg_m3"].items())

    # Unlike the release-interval study above, this retains a 1-s parcel
    # release interval and refines only chronological transport updates.
    # With constant U, Euler advection is exact here; this is still retained
    # as an explicit regression check that the event clock itself is causal.
    temporal = []
    for transport_dt in (0.5, 0.25, 0.125):
        cfg = Config(release_dt_s=1.0, transport_dt_s=transport_dt, end_s=60.0)
        result = run_snapshots(schedule_a(), cfg, receptors, [30.0, 60.0])
        temporal.append({"transport_dt_s": transport_dt,
                         "at_30_s_kg_m3": result["snapshots"][0]["concentration_kg_m3"],
                         "ledger_at_60_s": result["snapshots"][1]["ledger"]})
    temporal_reference = temporal[-1]["at_30_s_kg_m3"]
    for row in temporal:
        row["max_abs_difference_from_0p125_s_reference_kg_m3"] = max(
            abs(value - temporal_reference[name]) for name, value in row["at_30_s_kg_m3"].items())

    payload = {
        "scope": "Synthetic causal time-local parcel/observer surrogate; not DEGADIS reproduction, NH3 model, or physical validation.",
        "physics": {
            "implemented": ["chronological piecewise mass emission", "past-only birth radius", "mass-carrying parcels", "ambient advection", "normalized Gaussian spreading", "source-parcel-outflow ledger"],
            "not_implemented": ["NH3 thermodynamics", "condensation", "absorption heat", "jet momentum", "dense-gas gravity current", "terrain/obstacles", "validated turbulent dispersion", "external dynamic validation"],
        },
        "causal_prefix_test": prefix,
        "mass_ledger_at_80_s": a["snapshots"][-1]["ledger"],
        "constant_rate_release_interval_refinement": constants,
        "constant_rate_transport_time_step_refinement": temporal,
        "observer_interval_refinement": {
            "meaning": "one mass-carrying parcel is released every release_dt_s; not legacy DEGADIS SSSUP observers",
            "intervals_s": [row["release_dt_s"] for row in constants],
        },
        "artifacts": {"time_local_observer.py_sha256": sha256(HERE / "time_local_observer.py"),
                      "run_experiments.py_sha256": sha256(Path(__file__))},
    }
    OUTPUT.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"saved {OUTPUT}")


if __name__ == "__main__":
    main()
