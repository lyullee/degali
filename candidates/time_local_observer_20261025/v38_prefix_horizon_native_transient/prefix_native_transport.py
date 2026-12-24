"""Prefix-horizon adapter for the unmodified native DEGADIS transient path.

This is deliberately an adapter, not a replacement plume model.  It calls
``degali.run.run_transient`` and therefore retains the native source,
observer, PSS, and SSG implementations.  Its only new operation is to create
an in-memory source record that ends at the requested analysis clock.  The
native routine may then calculate ALEPH and RMAX from that *known prefix*, but
cannot inspect a later source-table row.

It is a causal refresh candidate, not a validation or production promotion:
the native observer formulation still uses one prefix-global ALEPH/RMAX per
refresh and does not provide a local obstacle/3-D solution.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import hashlib
import math

import numpy as np


REPOSITORY = Path(__file__).resolve().parents[3]
SRC = REPOSITORY / "src"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _native_imports():
    import sys
    if str(SRC) not in sys.path:
        sys.path.insert(0, str(SRC))
    from degali.io.inp import Case, SourceTable
    from degali.run import run_transient
    return Case, SourceTable, run_transient


def _left_hold(source, field: str, horizon_s: float) -> float:
    """Return the last *available* value without interpolation past a knot."""
    index = int(np.searchsorted(source.time, horizon_s, side="right")) - 1
    if index < 0:
        raise ValueError("no source sample available at or before horizon")
    return float(np.asarray(getattr(source, field), dtype=float)[index])


def truncate_source(case, horizon_s: float, *, endpoint_state: dict | None = None):
    """Return a copied case whose source has no samples after ``horizon_s``.

    ``SourceTable.tend`` is its third-from-last clock.  Two tiny terminal rows
    therefore make the evaluated endpoint exactly ``horizon_s`` while
    preserving a well-formed native table.  They are never available to the
    caller as future forcing: the candidate records the analysis horizon and
    refuses all requests beyond it.
    """
    NativeCase, SourceTable, _ = _native_imports()
    if not math.isfinite(horizon_s) or horizon_s <= 0.0:
        raise ValueError("horizon_s must be finite and positive")
    src = case.source
    if horizon_s > float(src.time[-1]):
        raise ValueError("horizon exceeds supplied source record")
    out = native_case_from(case)
    fields = ("rate", "radius", "wc", "temp", "fracv", "enthalpy", "rho")
    mask = src.time < horizon_s
    # Native ``SourceTable.tend`` points at the third-from-last row and its
    # usual end-of-release convention has zero source rate at that clock.
    # Preserve that convention without accepting any later physical row.
    time = np.concatenate((src.time[mask], [horizon_s, horizon_s + 0.5, horizon_s + 1.5]))
    if len(time) < 3 or np.any(np.diff(time) <= 0.0):
        raise ValueError("source needs strictly increasing clocks before horizon")
    values = {}
    endpoint_state = {} if endpoint_state is None else dict(endpoint_state)
    unknown = set(endpoint_state).difference(fields)
    if unknown:
        raise ValueError(f"unknown endpoint state fields: {sorted(unknown)}")
    for field in fields:
        column = np.asarray(getattr(src, field), dtype=float)
        # Never interpolate a segment whose right bracket is in the future.
        # A caller with a measured state at the refresh clock may supply it;
        # otherwise the deliberately conservative contract is left-hold.
        at_horizon = float(endpoint_state[field]) if field in endpoint_state else _left_hold(src, field, horizon_s)
        if not math.isfinite(at_horizon):
            raise ValueError(f"endpoint state {field} must be finite")
        terminal = 0.0 if field == "rate" else at_horizon
        # The stop row and its two structural rows are not later physical
        # forcing.  They encode a finite-clock shutdown required by DEG1.
        values[field] = np.concatenate((column[mask], [terminal, terminal, terminal]))
    out.source = SourceTable(time=time, **values)
    return out


def native_case_from(case):
    """Copy a compatible fixture into the repository's public Case type."""
    NativeCase, SourceTable, _ = _native_imports()
    payload = {
        name: deepcopy(getattr(case, name))
        for name in NativeCase.__dataclass_fields__ if hasattr(case, name)
    }
    out = NativeCase(**payload)
    src = case.source
    out.source = SourceTable(**{
        name: np.asarray(getattr(src, name), dtype=float).copy()
        for name in ("time", "rate", "radius", "wc", "temp", "fracv", "enthalpy", "rho")
    })
    return out


@dataclass(frozen=True)
class PrefixStateContract:
    """Auditable statement of the candidate's time ownership."""

    analysis_horizon_s: float
    source_end_s: float
    future_source_rows_visible: bool
    endpoint_policy: str
    cutoff_rate_kg_s: float
    terminal_padding_s: float
    left_hold_continuation_mass_upper_kg: float
    native_driver_modified: bool
    native_aleph_rmax_scope: str
    excluded_claims: tuple[str, ...]


class PrefixHorizonNativeTransient:
    """Execute one native transient refresh using only a declared past."""

    def __init__(self, case, *, horizon_s: float, er1=None, er2=None, nobs: int = 3,
                 endpoint_state: dict | None = None):
        if not isinstance(nobs, int) or isinstance(nobs, bool) or nobs < 3:
            raise ValueError("nobs must be an integer >= 3")
        self.original_case = case
        self.horizon_s = float(horizon_s)
        self.endpoint_state = {} if endpoint_state is None else dict(endpoint_state)
        self.case = truncate_source(case, self.horizon_s, endpoint_state=self.endpoint_state)
        self.er1, self.er2, self.nobs = er1, er2, nobs
        self.contract = PrefixStateContract(
            analysis_horizon_s=self.horizon_s,
            source_end_s=float(self.case.source.tend),
            future_source_rows_visible=False,
            endpoint_policy="caller_supplied" if self.endpoint_state else "left_hold",
            cutoff_rate_kg_s=_left_hold(case.source, "rate", self.horizon_s),
            terminal_padding_s=1.5,
            left_hold_continuation_mass_upper_kg=(
                _left_hold(case.source, "rate", self.horizon_s) * 1.5
            ),
            native_driver_modified=False,
            native_aleph_rmax_scope="single native refresh; extrema only over truncated source prefix",
            excluded_claims=(
                "not a local-ALEPH/local-RMAX observer reformulation",
                "not obstacle-resolving or 3-D transport",
                "not an NH3 validation or production qualification",
            ),
        )

    def run(self):
        _, _, run_transient = _native_imports()
        # All forcing ends at the finite prefix.  Native downwind integration
        # then evolves the emitted observers; it makes no new source-table
        # query after the cutoff.  This yields actual PSS/SSG rows rather than
        # merely a source handoff.
        return run_transient(
            self.case, er1=self.er1, er2=self.er2, nobs=self.nobs,
            profile_end_time_s=None, times=None,
        )

    def audit(self, output) -> dict:
        h = output.source.handoff()
        return {
            "contract": self.contract.__dict__,
            "native_source_handoff": {
                "aleph": float(h["aleph"]), "rmax_m": float(h["rmax"]),
                "tend_s": float(h["tend"]),
            },
            "observer_count": len(output.field.observers),
            "observer_failures": len(output.field.failures),
            "row_count": int(len(output.field.rows)),
            "native_files_sha256": {
                "run.py": sha256(SRC / "degali" / "run.py"),
                "driver.py": sha256(SRC / "degali" / "core" / "driver.py"),
                "observer.py": sha256(SRC / "degali" / "core" / "observer.py"),
                "transient.py": sha256(SRC / "degali" / "core" / "transient.py"),
            },
        }


def fixed_sensor_concentration(output, *, distance_m: float, time_s: float) -> dict:
    """Extract a native DEG3 snapshot concentration at one fixed receptor.

    The accessor uses the existing ``TimeSort.run`` path (including its
    native along-wind correction), then only linearly interpolates *inside*
    the assembled distance support.  It never fabricates a zero for an
    unsupported time, a snapshot with fewer than three observers, or a
    receptor outside the cloud rows.
    """
    if not (math.isfinite(distance_m) and math.isfinite(time_s)):
        raise ValueError("sensor distance and time must be finite")
    snapshots = output.sorter.run(np.asarray([time_s], dtype=float))
    if not snapshots:
        return {"status": "WITHHELD_INSUFFICIENT_NATIVE_OBSERVERS", "time_s": time_s,
                "distance_m": distance_m}
    rows = snapshots[0].rows
    x, cc = rows[:, 0], rows[:, 4]  # ccstr: native along-wind corrected kg/m3
    if distance_m < float(x[0]) or distance_m > float(x[-1]):
        return {"status": "WITHHELD_OUTSIDE_NATIVE_CLOUD_SUPPORT", "time_s": time_s,
                "distance_m": distance_m, "support_m": [float(x[0]), float(x[-1])]}
    cc_value = float(np.interp(distance_m, x, cc))
    return {
        "status": "COMPLETED_NATIVE_DEG3_ACCESSOR", "time_s": time_s,
        "distance_m": distance_m, "cc_kg_m3": cc_value,
        # Each transient observer owns a possibly different mixing table;
        # output.source.thermo.table is not a valid universal cc->yc map.
        # Report only the native assembled mass concentration here.
        "mole_fraction": None, "volume_percent": None,
        "composition_conversion": "WITHHELD_PER_OBSERVER_MIXING_TABLE_NOT_RECONSTRUCTED",
        "support_m": [float(x[0]), float(x[-1])], "native_observer_rows": int(len(rows)),
    }
