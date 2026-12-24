# TI021 dense/dilute two-branch residual diagnostic — 2026-10-26

## Purpose

Before adding a dilute 3-D receiver to the accepted single-layer prediction,
test whether the existing resolved 3-D signal has a residual direction that
can reduce the 600 s dose error.  This is a **diagnostic lower-bound scan**,
not a candidate: the scalar is not physically prescribed and cannot be used
as a fitted correction.

## Fixed artifacts

| branch | artifact | all-positive 600 s dose MAPE |
| --- | --- | ---: |
| dense current | `ti021-current-code-repro-s005-2026-10-19.json` | 26.2291% |
| existing full 3-D resolved signal | `ti021-3d-finalcode-600s-2026-10-17.json` | 91.8027% |

For every positive-dose sensor, the diagnostic was
`D_dense + λ D_3D`, with a single global `λ ∈ [0, 2]`.  Sensor identities,
routes, heights, distances, source terms, and time histories were unchanged.

## Result

| global λ | MAPE |
| ---: | ---: |
| 0 | 26.2291% |
| 0.01 | 26.2428% |
| 0.02 | 26.2565% |
| 0.05 | 26.2977% |
| 0.10 | 26.3664% |
| 0.20 | 27.0966% |
| 0.50 | 30.7003% |
| 1.00 | 37.1224% |

The global non-negative optimum is **λ = 0**.  Therefore the available 3-D
branch is not a missing contribution that can be added to the dense-current
solution; even a 1% global addition increases the metric.

The same result holds at 0.4 m.  At 2.4 and 4.4 m a separately fitted
height-specific scalar can reduce MAPE modestly, but that is explicitly
disallowed by the goal and is not a physical two-receiver coupling.  At 6.4 m
the constrained scan remains above 35%.

| height | N positive | dense MAPE | 3-D MAPE | diagnostic best λ | diagnostic MAPE |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.4 m | 28 | 25.1230% | 89.6542% | 0.000 | 25.1230% |
| 2.4 m | 22 | 22.6386% | 93.8527% | 0.116 | 20.9567% |
| 4.4 m | 21 | 25.4897% | 89.1285% | 0.183 | 24.8468% |
| 6.4 m | 13 | 35.8820% | 97.2809% | 2.000 | 35.0101% |

## Consequence

The next valid model is not an additive blend.  It must derive a branch split
at the source/handoff face from state variables (composition, density,
enthalpy, and all outward face fluxes), then solve the dense and dilute
branches independently with a common mass/species/momentum/energy ledger.
Until that split and receiver exist, a claimed 10% MAPE result would require
an observation-derived correction and is rejected.

## Reproduction

```powershell
& .\.venv\Scripts\python.exe tools\audit_ti021_dual_branch_residual.py `
  --dense outputs\ti021-current-code-repro-s005-2026-10-19.json `
  --resolved-3d outputs\ti021-3d-finalcode-600s-2026-10-17.json `
  --output outputs\ti021-dual-branch-residual-audit-2026-10-26.json
```
