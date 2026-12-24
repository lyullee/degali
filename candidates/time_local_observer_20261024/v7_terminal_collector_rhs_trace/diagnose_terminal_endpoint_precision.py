"""Read-only forward/inverse precision audit for the 180 s terminal observer."""
from __future__ import annotations

from decimal import Decimal, getcontext
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
V5 = REPOSITORY / "candidates" / "time_local_observer_20261024" / "v5_native_prefix_grid_convergence" / "run_grid_convergence.py"
OUT = HERE / "endpoint_precision_roundtrip.json"
getcontext().prec = 80


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def d(value: float) -> Decimal:
    """Exact decimal representation of the stored IEEE-754 float."""
    return Decimal.from_float(float(value))


def load_v5():
    spec = importlib.util.spec_from_file_location("v5_endpoint_precision", V5)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load v5")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> None:
    if OUT.exists():
        raise FileExistsError(OUT)
    v5 = load_v5()
    log: list[dict] = []
    module, transient = v5.load_candidate(9, log)
    original = transient.TransientRun._crossings
    captures: list[dict] = []

    def capture(self, t0):
        tup, tdown, pup, pdn = original(self, t0)
        if t0 > 170.0:
            kin = self.kin
            radius = self.v.radg_at(tdown)
            captures.append({
                "t0": float(t0), "tup": float(tup), "tdown": float(tdown),
                "rmax": float(kin.rmax), "aleph": float(kin.aleph),
                "alpha1": float(kin.alpha1), "radg_end": float(radius),
                "position_end": float(kin.position(tdown, t0)),
                "edge_end": float(kin.position(tdown, t0) - radius),
                "pup": bool(pup), "pdn": bool(pdn),
            })
        return tup, tdown, pup, pdn

    transient.TransientRun._crossings = capture
    module.run_prefix(module.prefix("a", 180.0), np.array([100.0, 200.0, 500.0]))
    if len(captures) != 1:
        raise RuntimeError(f"expected exactly one terminal observer, got {len(captures)}")
    row = captures[0]
    t0, tend, rmax, aleph, alpha1, radius = (row[k] for k in ("t0", "tdown", "rmax", "aleph", "alpha1", "radg_end"))
    delta = d(tend) - d(t0)
    q = d(rmax) - d(radius)
    inverse_duration = getcontext().power(q, Decimal(1) / d(alpha1)) / d(aleph)
    inverse_t0 = d(tend) - inverse_duration
    forward_position = getcontext().power(d(aleph) * delta, d(alpha1)) - d(rmax)
    # The terminal observer is at the *upwind* edge x=-R, so the relevant
    # residual is x+R, not the downwind-edge expression x-R.
    residual_hp = forward_position + d(radius)
    inverse_forward_position = getcontext().power(d(aleph) * inverse_duration, d(alpha1)) - d(rmax)
    inverse_forward_residual = inverse_forward_position + d(radius)
    velocity = d(alpha1) * getcontext().power(d(aleph), d(alpha1)) * getcontext().power(delta, d(alpha1) - Decimal(1))
    reconstruction = d(tend) - inverse_t0
    data = {
        "status": "COMPLETED_READ_ONLY_ENDPOINT_PRECISION_AUDIT",
        "scope": {"source_or_kinematics_modified": False, "endpoint_tolerance_changed": False},
        "float_inputs": {key: row[key] for key in ("t0", "tup", "tdown", "rmax", "aleph", "alpha1", "radg_end", "position_end")},
        "float_upwind_residual_m": float(row["position_end"] + row["radg_end"]),
        "float_hex": {key: float(row[key]).hex() for key in ("t0", "tdown", "rmax", "aleph", "alpha1", "radg_end", "position_end")},
        "exact_float_high_precision": {
            "tend_minus_t0_s": str(delta), "rmax_minus_radg_end_m": str(q),
            "inverse_duration_s": str(inverse_duration), "inverse_t0_s": str(inverse_t0),
            "forward_position_m": str(forward_position), "forward_plus_radg_end_m": str(residual_hp),
            "stored_t0_minus_inverse_t0_s": str(d(t0) - inverse_t0),
            "forward_plus_radg_using_exact_inverse_duration_m": str(inverse_forward_residual),
            "endpoint_velocity_m_s": str(velocity),
            "time_roundtrip_error_times_velocity_m": str((inverse_t0 - d(t0)) * velocity),
        },
        "interpretation": "The terminal point is the upwind edge. This contrasts the stored float release time with the high-precision inverse formed from the same stored physical inputs. Near-zero exact-inverse residual plus a residual predicted by inverse-to-stored-time roundtrip error identifies endpoint-generation rounding, not finite physical traversal.",
        "hashes": {"candidate": sha256(Path(__file__)), "v5": sha256(V5)},
    }
    OUT.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(data["float_inputs"], indent=2))
    print(json.dumps(data["exact_float_high_precision"], indent=2))


if __name__ == "__main__":
    main()
