# TI021 interface-path decision record — 2026-10-26

## Decision

Do **not** promote an x-only, a posteriori branch blend as the route from the
current TI021 dense-layer result to a 10% dose MAPE.  A face-resolved receiver
is still required for a future three-dimensional coupling, but the available
TI021 evidence shows that simply forwarding lateral and roof packets cannot
explain, or plausibly remove, the current 26.229% error.

This is a boundary-of-applicability decision, not a claim that the existing
dense-layer model is qualified for field prediction.

## What was checked

`integral_obstacle_patch` records species rates on all six external faces and
`all_boundary_trace` continues positive packets from every open x/y/z face.
This provides a direct test of the common explanation that the error was
caused by an x-max-only continuation.  The following are existing full-600 s
diagnostic runs; all are explicitly passive/isothermal and their frozen
carriers did not satisfy the flow-convergence gate, so none is a validation
candidate.

| Diagnostic run | Positive x-max export (kg) | Positive lateral + roof export (kg) | Non-x fraction | Dose MAPE | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| Initial prism, fence | 4,962.6046 | 11.8341 | 0.2379% | 97.4064% | carrier not converged |
| Integral-to-patch, fence | 4,714.8793 | 1.7968 | 0.0381% | 83.9697% | carrier not converged |
| Integral-to-patch, no fence | 4,710.6235 | 6.0527 | 0.1283% | 70.1743% | carrier not converged |

The non-x fractions are positive `(y_min + y_max + z_max) / x_max`; they use
the exact saved face-rate ledgers, not an inferred concentration fraction.
They are small enough that adding the already-implemented all-face observation
operator cannot credibly turn the 26.229% dense-layer score into less than
10%.  It would also be physically wrong to multiply those packets to force an
effect.

## Separate limitations that must not be conflated

The persistent binary-mixture handoff used by the resolved 3-D route accepts
only an interior x plane.  Its HDF schema preserves mixture, species,
enthalpy and tangential-momentum fluxes, but does not persist a multi-face
boundary.  A z-resolved dense-layer receiver was implemented on 2026-10-26,
but the available donor failed the receiver positivity gate at the first step:
the marked donor carried 1,432,385.482 kg mixture mass for only 3,295.333 kg
species (species/mixture = 0.00230059).  It is therefore not an eligible
TI021 prediction or MAPE result.

These facts lead to two distinct requirements:

1. A future three-dimensional handoff must export and receive x, lateral and
   roof faces with their total mass, species, enthalpy, and all momentum
   components.  The present HDF x-plane contract is insufficient for this.
2. Before that coupling can be scored, the near-field donor must provide a
   physically admissible dense/dilute split.  Replacing the ambient carrier
   with a species-proportional surrogate would violate the solved mixture
   state and was rejected.

## Residual evidence from the current scored model

The current conserved dense-layer score
`ti021-current-code-repro-s005-2026-10-19.json` has 84 positive-dose sensors:

| Height | Sensors | Dose MAPE | Mean signed relative error |
| ---: | ---: | ---: | ---: |
| 0.4 m | 28 | 25.123% | -7.874% |
| 2.4 m | 22 | 22.639% | -7.576% |
| 4.4 m | 21 | 25.490% | -7.565% |
| 6.4 m | 13 | 35.882% | -22.189% |

The error is not confined to the 6.4 m group: both over- and under-prediction
occur immediately behind and around the fence.  This rules out a global
vertical amplitude correction.  The separate additive-resolved-3D diagnostic
also found its optimum global nonnegative weight at zero; any positive amount
increased MAPE from 26.229%.

## Consequence for the next implementation

The next defensible development item is not another observation-side vertical
or branch coefficient.  It is a source-state contract and a state-derived
receiver dispatch: density/buoyancy, species fraction, enthalpy, and all three
velocity components must classify material at the local interface before it
is handed to either the shallow density-current or dilute three-dimensional
receiver.  It must then pass species, mixture, energy, and momentum ledgers
on a common 600 s clock before an unseen sensor dose is scored.

Until that exists, the 26.229% result remains an experimental screening
diagnostic; the 91.803% resolved-3D diagnostic and the failed z-resolved
handoff must not be presented as supporting quantitative improvement.

## Reproduction sources

- `outputs/ti021-integral-patch-released-mixture-flow1000-2026-10-17.json`
- `outputs/ti021-integral-to-patch-released-mixture-flow1000-2026-10-17.json`
- `outputs/ti021-integral-to-patch-released-mixture-no-obstacle-flow1000-2026-10-17.json`
- `outputs/ti021-current-code-repro-s005-2026-10-19.json`
- `outputs/ti021-dual-branch-residual-audit-2026-10-26.json`
- `docs/TI021_Z_RESOLVED_PACKET_APPLICABILITY_AUDIT_2026-10-26.md`
