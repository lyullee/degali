"""Causal-prefix probe that calls the unmodified native DEGADIS transient core.

This is deliberately a *small controlled experiment*, not a replacement
transport solver.  At each reporting time it rebuilds the native source,
observer and PSS/SSG downwind calculation from the source prefix known at that
time.  Consequently a change that starts after ``cutoff_s`` cannot influence a
computed field at or before that time.  Unsupported receptor/time pairs are
recorded as such; they are never substituted with zero concentration.

It uses a resolved, single-phase synthetic NH3 ground source.  It does not
claim a phase-resolved NH3/water closure, field validation, or an efficient
online implementation.  The real warm098 contract is fingerprinted as
provenance only and is not reinterpreted as a new source solution.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[3]
NH3_ROOT = Path(r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가")
VENDOR = NH3_ROOT / "vendor" / "degadisx_pkg"
NH3_SRC = NH3_ROOT / "src"
CONTRACT = NH3_ROOT / "results" / "ress_revision_20261024" / "time_local_source_handoff" / "warm098_contract.json"
for location in (VENDOR, NH3_SRC):
    if str(location) not in sys.path:
        sys.path.insert(0, str(location))

from degadisx import run_transient  # noqa: E402
from ammonia_risk.degadis_transient_v98a import (  # noqa: E402
    DegadisGroundCase,
    build_ground_gas_case,
)


class UnsupportedReceptor(RuntimeError):
    """The native field did not span a requested receptor at the report time."""


@dataclass(frozen=True)
class PrefixSpec:
    arm: str
    report_time_s: float
    source_time_s: np.ndarray
    source_rate_kg_s: np.ndarray


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def synthetic_source(arm: str) -> tuple[np.ndarray, np.ndarray]:
    """Two histories identical through 120 s and intentionally different after."""
    time_s = np.arange(0.0, 161.0, 10.0)
    rate = np.ones_like(time_s)
    if arm == "b":
        rate[time_s > 120.0] = 3.0
    elif arm != "a":
        raise ValueError("arm must be 'a' or 'b'")
    return time_s, rate


def prefix(arm: str, report_time_s: float) -> PrefixSpec:
    time_s, rate = synthetic_source(arm)
    keep = time_s <= report_time_s
    if keep.sum() < 2 or time_s[keep][-1] != report_time_s:
        raise ValueError("report time must be an existing source knot after 0 s")
    return PrefixSpec(arm, float(report_time_s), time_s[keep], rate[keep])


def run_prefix(spec: PrefixSpec, receptors_m: np.ndarray) -> dict:
    """Run the genuine source -> observer -> PSS/SSG route from one prefix."""
    settings = DegadisGroundCase(
        wind_speed_m_s=3.5,
        wind_height_m=2.0,
        roughness_m=0.03,
        stability_class=4,
        ambient_temperature_k=291.85,
        relative_humidity_pct=60.0,
        source_temperature_k=239.82,
        source_radius_m=2.0,
        averaging_time_s=60.0,
        lower_cutoff_mole_fraction=1.0e-7,
    )
    case = build_ground_gas_case(
        spec.source_time_s,
        spec.source_rate_kg_s,
        settings=settings,
        title=f"synthetic causal-prefix arm {spec.arm} t={spec.report_time_s:g}s",
    )
    # Every observer release lies in the supplied prefix.  This is an input
    # restriction, not a patch to native observer kinematics.
    # The native supervisor validates explicit release values against its
    # source-prefix-specific natural window.  Supplying a callback lets the
    # core disclose that window first; the returned grid contains no time
    # outside the prefix case being solved.
    release_window: dict[str, tuple[float, float]] = {}
    def releases(bounds: tuple[float, float]) -> np.ndarray:
        release_window["bounds"] = (float(bounds[0]), float(bounds[1]))
        return np.linspace(bounds[0], bounds[1], 9)
    native = run_transient(
        case,
        times=np.array([spec.report_time_s]),
        observer_release_times=releases,
        sigxfl=True,
    )
    snap = native.snapshots[0]
    if len(snap) < 2:
        raise UnsupportedReceptor("native snapshot has fewer than two field rows")
    x = np.asarray(snap.column("dist"), float) + case.oodist
    yc = np.asarray(snap.column("yc"), float)
    temp = np.asarray(snap.column("temp"), float)
    if np.any(np.diff(x) < 0.0) or np.any(temp <= 0.0):
        raise RuntimeError("native snapshot has invalid interpolation coordinates")

    failures = [
        {"index": int(o.index), "failure": o.failure}
        for o in native.field.observers if o.failure is not None
    ]
    # A snapshot can geometrically cover a receptor even when some native
    # observer integrations failed.  We have not established which spatial
    # part of that field the failed observer would have supplied, so treating
    # the interpolated value as a valid receptor prediction would hide an
    # unresolved failure.  Withhold all receptor values for this run instead
    # of zero-filling or deleting the failed observer.
    strict_field_valid = not failures
    values: dict[str, dict] = {}
    for receptor in receptors_m:
        if not strict_field_valid:
            values[str(float(receptor))] = {
                "status": "WITHHELD_NATIVE_OBSERVER_FAILURE",
                "native_observer_failures": failures,
                "concentration_mole_fraction": None,
            }
            continue
        if receptor < x[0] or receptor > x[-1]:
            values[str(float(receptor))] = {
                "status": "UNSUPPORTED_NATIVE_FIELD_EXTENT",
                "support_m": [float(x[0]), float(x[-1])],
                "concentration_mole_fraction": None,
            }
            continue
        values[str(float(receptor))] = {
            "status": "SUPPORTED",
            "support_m": [float(x[0]), float(x[-1])],
            "concentration_mole_fraction": float(np.interp(receptor, x, yc)),
            "temperature_K": float(np.interp(receptor, x, temp)),
        }
    return {
        "report_time_s": spec.report_time_s,
        "arm": spec.arm,
        "source_prefix_end_s": float(spec.source_time_s[-1]),
        "source_rows_active": int(len(spec.source_time_s)),
        "observer_release_times_s": np.linspace(*release_window["bounds"], 9).tolist(),
        "native_core": {
            "source": "run_source / SourceRun / Blanket",
            "observer": "TransientRun / Observer",
            "downwind": "Downwind PSS/SSG",
            "observer_count": len(native.field.observers),
            "observer_failures": failures,
            "strict_field_valid": strict_field_valid,
        },
        "receptors": values,
    }


def compare_prefixes(left: dict, right: dict) -> dict:
    comparison: dict[str, dict] = {}
    for receptor, lrow in left["receptors"].items():
        rrow = right["receptors"][receptor]
        if lrow["status"] != "SUPPORTED" or rrow["status"] != "SUPPORTED":
            comparison[receptor] = {
                "status": "UNSUPPORTED_NOT_ZERO_FILLED",
                "left": lrow["status"],
                "right": rrow["status"],
            }
            continue
        delta = abs(lrow["concentration_mole_fraction"] - rrow["concentration_mole_fraction"])
        comparison[receptor] = {
            "status": "SUPPORTED",
            "absolute_difference_mole_fraction": delta,
            "identical_within_1e-12": bool(delta <= 1.0e-12),
        }
    return comparison


def main() -> None:
    output = HERE / "result_strict.json"
    if output.exists():
        raise FileExistsError(output)
    report_times = (60.0, 90.0, 120.0)
    receptors = np.array([100.0, 200.0, 500.0])
    started = time.perf_counter()
    runs: dict[str, dict] = {}
    comparisons: dict[str, dict] = {}
    for report_time in report_times:
        left = run_prefix(prefix("a", report_time), receptors)
        right = run_prefix(prefix("b", report_time), receptors)
        runs[f"a_{report_time:g}"] = left
        runs[f"b_{report_time:g}"] = right
        comparisons[str(report_time)] = compare_prefixes(left, right)
    supported = [
        value for compared in comparisons.values() for value in compared.values()
        if value["status"] == "SUPPORTED"
    ]
    data = {
        "status": "COMPLETED_SYNTHETIC_PREFIX_NATIVE_CORE_PROBE",
        "scope": {
            "is_production_time_local_transport": False,
            "is_field_validation": False,
            "is_phase_resolved_NH3_water_model": False,
            "claim": "For matching source prefixes, the unmodified native heavy-gas core receives identical prefix-only input at each report time.",
        },
        "protocol": {
            "cutoff_s": 120.0,
            "histories": "a and b are 1 kg/s through 120 s; b changes to 3 kg/s after 120 s",
            "report_times_s": list(report_times),
            "receptors_m": receptors.tolist(),
        "failure_policy": "when any native observer fails, withhold all receptors; never replace a failure or unsupported value with zero",
        },
        "runs": runs,
        "comparisons": comparisons,
        "supported_pair_count": len(supported),
        "all_supported_pairs_identical_within_1e-12": bool(supported) and all(
            entry["identical_within_1e-12"] for entry in supported
        ),
        "elapsed_s": time.perf_counter() - started,
        "hashes": {
            "candidate": sha256(Path(__file__)),
            "native_run": sha256(VENDOR / "degadisx" / "run.py"),
            "native_transient": sha256(VENDOR / "degadisx" / "core" / "transient.py"),
            "native_downwind": sha256(VENDOR / "degadisx" / "core" / "downwind.py"),
            "warm098_contract_provenance_only": sha256(CONTRACT),
        },
        "remaining_unclosed": [
            "persistent parcel-to-parcel momentum transfer",
            "one-pass online field evolution without prefix reruns",
            "NH3-water phase and absorption closure",
            "warm098 receptor validation",
            "physical validity of the legacy thermal table boundary",
        ],
    }
    output.write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(data, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
