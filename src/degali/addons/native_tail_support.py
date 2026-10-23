"""Research support audits and explicit finite-cloud receptor convolution.

No public entry point infers tail clearance from a missing native snapshot.
The finite-cloud evaluator needs an external, per-snapshot completeness
certificate. Native midpoint observers do NOT supply that certificate.
Outputs are mass concentrations, not ppm or a qualified dose calculation.
"""
from __future__ import annotations

import math
import numpy as np
from numpy.polynomial.legendre import leggauss


def audit_native_time_support(sorter, time_s: float) -> dict:
    """Inspect stored profile support without calling the lossy run() filter."""
    if not math.isfinite(time_s):
        raise ValueError("finite time required")
    profiles = list(sorter.tr.observers)
    active, failed, unavailable, empty = [], [], [], []
    for i, observer in enumerate(profiles):
        if getattr(observer, "failure_type", None) or getattr(observer, "failure", None):
            failed.append(i)
        a = np.asarray(observer.rows, float)
        if a.size == 0:
            empty.append(i)  # absent provenance is not proof of ambient-only collection
            continue
        if (a.ndim != 2 or a.shape[1] != 10 or not np.all(np.isfinite(a))
                or np.any(np.diff(a[:, 1]) <= 0)):
            failed.append(i)
            continue
        if len(a) >= 2 and a[0, 1] <= time_s <= a[-1, 1]:
            active.append(i)
        else:
            unavailable.append(i)
    if failed:
        status = "FAILED_OBSERVER"
    elif not active:
        status = "NO_TEMPORAL_SUPPORT"
    elif len(active) < 3:
        status = "SPARSE_OBSERVERS"
    elif unavailable or empty:
        status = "INCOMPLETE_OBSERVER_SUPPORT"
    else:
        status = "SNAPSHOT_AVAILABLE_NOT_TAIL_CERTIFIED"
    return dict(time_s=float(time_s), status=status, observer_count=len(profiles),
                active_observer_indices=active, failed_observer_indices=sorted(set(failed)),
                unavailable_observer_indices=unavailable, empty_observer_indices=empty,
                tail_clearance_certified=False, missing_value_is_zero=False)


def finite_cloud_receptor_mass_concentration(
    rows, receptors_m, *, sigxco: float, sigxp: float, sigxmd: float,
    complete_cloud: bool = False, support_evidence_id: str = "",
    height_m: float = 0.0, alpha1: float = 1.0, quadrature_order: int = 12,
) -> dict:
    """Convolve a COMPLETE piecewise-linear cloud at arbitrary fixed x.

    Eleven-column raw snapshot rows use native global distances and uncorrected
    cc in column 3. At a target x the native target-based +/-4sigma window is
    kept; source-dependent sigma is integrated piecewise inside the cloud.
    This extends the spatial output domain, not the input observer records.
    A zero outside this finite kernel is a MODEL-TRUNCATION zero, not a claim
    that an untruncated Gaussian or the real atmosphere is identically zero.
    No endpoint concentration continuation or missing-observer filling occurs.
    """
    a = np.asarray(rows, float)
    targets = np.asarray(receptors_m, float)
    if (a.ndim != 2 or a.shape[1] != 11 or len(a) < 3
            or not np.all(np.isfinite(a)) or np.any(np.diff(a[:, 0]) <= 0)
            or np.any(a[:, 3] < 0) or np.any(a[:, 8] <= 0)):
        raise ValueError("at least three finite increasing raw cloud rows required")
    if (targets.ndim != 1 or not len(targets) or not np.all(np.isfinite(targets))
            or not all(math.isfinite(v) for v in (sigxco, sigxp, sigxmd, height_m, alpha1))
            or sigxco <= 0 or sigxp <= 0 or sigxmd < 0 or height_m < 0 or alpha1 <= 0
            or not isinstance(quadrature_order, int) or quadrature_order < 2):
        raise ValueError("invalid receptor, spread, height or quadrature settings")
    values = np.full(len(targets), np.nan)
    statuses = np.full(len(targets), "UNRESOLVED_CLOUD_COMPLETENESS", dtype=object)
    if not complete_cloud or not support_evidence_id.strip():
        return dict(concentration_kg_m3=values, status=statuses,
                    support_evidence_id=support_evidence_id, physical_accuracy_qualified=False)
    x, x0, cc, sz = a[:, 0], a[:, 1], a[:, 3], a[:, 8]
    # A target-dependent virtual origin needs a policy outside the cloud. Only
    # a constant virtual-origin cloud is currently certified by this prototype.
    if not np.allclose(x0, x0[0], rtol=0, atol=1e-10):
        raise ValueError("variable virtual-origin continuation is not certified")
    nodes, weights = leggauss(quadrature_order)
    for j, target in enumerate(targets):
        spread = target - x0[0]
        if spread < sigxmd:
            if target < x[0] or target > x[-1]:
                values[j] = 0.0
                statuses[j] = "MODEL_SUPPORTED_ZERO_NO_KERNEL"
            else:
                depth = float(np.interp(target, x, sz))
                values[j] = float(np.interp(target, x, cc))*math.exp(-(height_m/depth)**alpha1)
                statuses[j] = "RESOLVED_FINITE_CLOUD"
            continue
        sigma = sigxco*spread**sigxp
        if sigma <= 0:
            raise ValueError("positive target sigma required")
        lo, hi = max(x[0], target-4*sigma), min(x[-1], target+4*sigma)
        if hi <= lo:
            values[j] = 0.0
            statuses[j] = "MODEL_SUPPORTED_ZERO_FOUR_SIGMA"
            continue
        total = 0.0
        for i in range(len(x)-1):
            left, right = max(lo, x[i]), min(hi, x[i+1])
            if right <= left:
                continue
            half, centre = (right-left)/2, (right+left)/2
            positions = centre+half*nodes
            fraction = (positions-x[i])/(x[i+1]-x[i])
            c = cc[i]+fraction*(cc[i+1]-cc[i])
            depth = sz[i]+fraction*(sz[i+1]-sz[i])
            local_sigma = sigxco*np.maximum(positions-x0[0], 0.)**sigxp
            local_sigma = np.where(local_sigma > 0, local_sigma, sigma)
            exponent = (target-positions)**2/(2*local_sigma**2)
            integral = c*np.exp(-(height_m/depth)**alpha1)*np.exp(-exponent)/local_sigma
            total += half*float(np.dot(weights, integral))/math.sqrt(2*math.pi)
        values[j] = total
        statuses[j] = "RESOLVED_FINITE_CLOUD"
    return dict(concentration_kg_m3=values, status=statuses,
                support_evidence_id=support_evidence_id,
                kernel_policy="native target +/-4sigma; variable source sigma; no renormalization",
                physical_accuracy_qualified=False)
