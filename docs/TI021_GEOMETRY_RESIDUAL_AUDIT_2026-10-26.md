# TI021 geometry-resolved dose residual audit — 2026-10-26

## Purpose and guardrail

This audit partitions the fixed 600 s dose predictions by the published TI021
receiver geometry.  It does **not** alter a model parameter, fit a receiver,
or select a sensor-dependent multiplier.  Its only purpose is to identify
which unresolved transport region has a residual large enough to justify a
new conservation-preserving physical state.

Coordinates are the solver coordinates already used by the hybrid run.  The
curved-fence centre is `(60, 320) m`, the wall radius is `50 m`, and the
wind-direction angle is `+6.1 deg` in those coordinates.  Positive-dose
sensors only are included, exactly as in the pre-existing dose MAPE metric.

## Accepted-reference diagnostic

Artifact: `outputs/ti021-elevated-sweep-2026-10-19/trans02.json`.
It is an experimental single-layer hybrid, not field-qualified.

| receiver group | positive N | dose MAPE | signed bias | median prediction/observation |
| --- | ---: | ---: | ---: | ---: |
| all positive receivers | 84 | 25.80% | -10.06% | 0.93 |
| fence sector | 22 | 14.39% | -1.25% | 1.00 |
| interior, >5 m clear of fence | 18 | 14.97% | +1.00% | 1.02 |
| lee of fence | 62 | 29.84% | -13.18% | 0.85 |
| lee, fence to 150 m | 35 | 35.64% | -16.63% | 0.74 |
| lee, 150--300 m | 16 | 13.70% | -3.35% | 1.01 |
| lee, >=300 m | 11 | 34.89% | -16.49% | 0.85 |
| lee at 0.4 m | 21 | 29.96% | -13.53% | 0.83 |
| lee at 6.4 m | 12 | 38.52% | -24.42% | 0.74 |

The residual is therefore not concentrated at the fence-facing or inside-
fence receivers.  It is concentrated downstream of the fence, especially
within the first 150 m and at the 6.4 m measurement level.  A uniform
front-stagnation slowdown is not a valid repair: its earlier full-event test
increased MAPE from 26.23% to 28.91%.

## Independent meteorology check

The baseline replayed a digitized mast history in `direction_only` mode:
relative yaw changes were retained, but the reduced-layer speed was fixed.
The registered independent alternative uses that same time history in
`measured` vector mode.  The model still rescales the 10 m history to the
declared reduced-layer mean speed; no gas receiver information is used.

| metric | direction-only reference | measured-vector candidate | change |
| --- | ---: | ---: | ---: |
| all-positive dose MAPE | 25.796% | 26.072% | +0.276 percentage points |
| runtime including audit | 50.90 s | 71.48 s | +20.58 s |
| lee-of-fence MAPE | 29.842% | 29.959% | +0.117 percentage points |
| lee, 0.4 m | 29.957% | 31.686% | +1.729 percentage points |
| lee, 6.4 m | 38.515% | 37.389% | -1.126 percentage points |

Mass/species conservation passed, but the candidate worsens the full metric
and populated low-height groups.  It is rejected and is not a promoted
model.  This check rules out the simple explanation that *meteorological
speed variability alone* creates the dominant downstream residual.

## Next physical hypothesis, bounded by this audit

The only justified next candidate is a **face-resolved downstream state
split**, not a global slowdown or additive 3-D signal:

1. derive blocked-face, wall-top, and side-face outgoing mass/species/
   horizontal-momentum fluxes directly from the obstacle-layer face ledger;
2. advance each as a separate conservative state with its own travel time and
   vertical support;
3. merge only through the fixed receiver operator, retaining a common total
   mass/species/momentum ledger; and
4. accept it only after one full 600 s run improves the overall, height, and
   geometry groups without receiver-derived parameters.

The existing full resolved 3-D signal cannot be added as a shortcut: a prior
non-negative global blend had its optimum at zero and worsened the metric even
at a 1% contribution.  The split must originate from physical face fluxes.

## Reproduction

```powershell
& .\.venv\Scripts\python.exe tools\audit_ti021_geometry_residual.py `
  --prediction outputs\ti021-elevated-sweep-2026-10-19\trans02.json `
  --output outputs\ti021-geometry-residual-audit-trans02-2026-10-26.json

& .\.venv\Scripts\python.exe tools\run_ti021_measured_wind_candidate.py `
  --wind-history outputs\ti021-meteorology-raw-mast-alpha0p1-2026-10-17.npz `
  --component-mode measured `
  --baseline outputs\ti021-elevated-sweep-2026-10-19\trans02.json `
  --advection-reference-x-m 810 --advection-speed-m-s 3.2 `
  --output outputs\ti021-measured-vector-trans02-600s-2026-10-26.json
```
