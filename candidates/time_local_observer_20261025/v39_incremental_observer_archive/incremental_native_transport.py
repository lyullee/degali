"""Incremental observer archive over the unmodified native DEGADIS path.

The native transient solver forms all observers using one completed-source
ALEPH/RMAX pair.  This candidate does not alter that solver.  Instead, at a
refresh clock it freezes the newly admissible observer profiles and their
native handoff.  A later refresh appends only observers with ``t0`` after the
last refresh; it never replaces an archived profile.  Historical detector
queries are served from the checkpoint that first owned their clock.

This is an executable causal-archive experiment, not a claim that native
observer kinematics are locally causal or that the archive conserves a single
global cloud mass across refreshes.
"""
from __future__ import annotations

from copy import copy, deepcopy
from dataclasses import dataclass
from pathlib import Path
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
V38 = HERE.parent / "v38_prefix_horizon_native_transient"
if str(V38) not in sys.path:
    sys.path.insert(0, str(V38))
from prefix_native_transport import PrefixHorizonNativeTransient, fixed_sensor_concentration


@dataclass(frozen=True)
class FrozenBatch:
    refresh_s: float
    aleph: float
    rmax_m: float
    tend_s: float
    observer_t0_s: tuple[float, ...]
    source_end_s: float
    endpoint_policy: str
    cutoff_rate_kg_s: float
    terminal_padding_mass_kg: float


class IncrementalNativeObserverArchive:
    """Append-only observer archive with explicit time ownership."""

    def __init__(self, case, *, er1=None, nobs: int = 30):
        if not isinstance(nobs, int) or nobs < 3:
            raise ValueError("nobs must be an integer >= 3")
        self.case, self.er1, self.nobs = case, er1, nobs
        self._last_refresh = -math.inf
        self._archived = []
        self._batches: list[FrozenBatch] = []
        self._checkpoints = []  # (refresh_s, native output); historical owner

    @property
    def batches(self):
        return tuple(self._batches)

    def refresh(self, horizon_s: float) -> FrozenBatch:
        if not math.isfinite(horizon_s) or horizon_s <= self._last_refresh:
            raise ValueError("refresh horizons must be finite and strictly increasing")
        run = PrefixHorizonNativeTransient(
            self.case, horizon_s=float(horizon_s), er1=self.er1, nobs=self.nobs,
        )
        output = run.run()
        h = output.source.handoff()
        # A profile becomes immutable when its native release clock is inside
        # this refresh interval.  Existing profiles are copied nowhere and
        # never recomputed/replaced on later refreshes.
        selected = [
            deepcopy(observer) for observer in output.field.observers
            if observer.t0 > self._last_refresh and observer.t0 <= horizon_s
        ]
        if not selected:
            raise RuntimeError("native refresh yielded no observer released within its owned interval")
        self._archived.extend(selected)
        contract = run.contract
        batch = FrozenBatch(
            refresh_s=float(horizon_s), aleph=float(h["aleph"]),
            rmax_m=float(h["rmax"]), tend_s=float(h["tend"]),
            observer_t0_s=tuple(float(o.t0) for o in selected),
            source_end_s=contract.source_end_s, endpoint_policy=contract.endpoint_policy,
            cutoff_rate_kg_s=contract.cutoff_rate_kg_s,
            terminal_padding_mass_kg=contract.left_hold_continuation_mass_upper_kg,
        )
        self._batches.append(batch)
        # Strip unreleased future-t0 observers from the historic checkpoint as
        # well.  A h1 query then has no latent h1-generated observer with a
        # release clock after h1, even if native release_times proposed one.
        checkpoint = copy(output)
        checkpoint.field = copy(output.field)
        checkpoint.field.observers = list(selected)
        checkpoint.sorter = copy(output.sorter)
        checkpoint.sorter.tr = checkpoint.field
        self._checkpoints.append((float(horizon_s), checkpoint))
        self._last_refresh = float(horizon_s)
        return batch

    def _historic_owner(self, time_s: float):
        for horizon, output in self._checkpoints:
            if time_s <= horizon:
                return horizon, output
        return None

    def _combined_sorter(self):
        if not self._checkpoints:
            raise RuntimeError("refresh before querying")
        # The newest sorter supplies only fixed stability coefficients.  Its
        # transient input is replaced by append-only archived profiles.
        _, newest = self._checkpoints[-1]
        sorter = copy(newest.sorter)
        field = copy(newest.field)
        field.observers = list(self._archived)
        sorter.tr = field
        return sorter

    def sensor(self, *, distance_m: float, time_s: float) -> dict:
        if not self._checkpoints:
            return {"status": "WITHHELD_NO_REFRESH", "time_s": time_s, "distance_m": distance_m}
        owner = self._historic_owner(time_s)
        if owner is not None:
            horizon, output = owner
            result = fixed_sensor_concentration(output, distance_m=distance_m, time_s=time_s)
            result.update(query_owner="FROZEN_CHECKPOINT", owner_refresh_s=horizon,
                          archived_observer_recomputed=False)
            return result
        sorter = self._combined_sorter()
        snapshots = sorter.run(np.asarray([time_s], dtype=float))
        if not snapshots:
            return {"status": "WITHHELD_INSUFFICIENT_NATIVE_OBSERVERS", "time_s": time_s,
                    "distance_m": distance_m, "query_owner": "APPEND_ONLY_ARCHIVE",
                    "archived_observer_recomputed": False}
        rows = snapshots[0].rows
        x, cc = rows[:, 0], rows[:, 4]
        if distance_m < float(x[0]) or distance_m > float(x[-1]):
            return {"status": "WITHHELD_OUTSIDE_NATIVE_CLOUD_SUPPORT", "time_s": time_s,
                    "distance_m": distance_m, "support_m": [float(x[0]), float(x[-1])],
                    "query_owner": "APPEND_ONLY_ARCHIVE", "archived_observer_recomputed": False}
        value = float(np.interp(distance_m, x, cc))
        status = "PHYSICAL_ZERO_NATIVE_SUPPORTED" if value == 0.0 else "COMPLETED_NATIVE_DEG3_ACCESSOR"
        return {"status": status, "time_s": time_s, "distance_m": distance_m,
                "cc_kg_m3": value, "support_m": [float(x[0]), float(x[-1])],
                "native_observer_rows": int(len(rows)), "query_owner": "APPEND_ONLY_ARCHIVE",
                "archived_observer_recomputed": False,
                "composition_conversion": "WITHHELD_PER_OBSERVER_MIXING_TABLE_NOT_RECONSTRUCTED"}

    def audit(self) -> dict:
        return {
            "model": "v39_incremental_observer_archive",
            "native_driver_modified": False,
            "frozen_local_kinematics": [batch.__dict__ for batch in self._batches],
            "archived_observer_count": len(self._archived),
            "mass_transport_scope": (
                "Each batch retains native observer/PSS/SSG transport from its own source prefix; "
                "there is no asserted single-cloud mass conservation across forced terminal cutoffs."
            ),
            "not_qualified": [
                "local ALEPH/RMAX reformulation", "detector validation", "3-D or obstacle transport",
                "global mass closure across refreshes",
            ],
        }
