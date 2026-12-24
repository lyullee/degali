# TI021 obstacle-TKE no-fit candidate — 2026-10-26

## Motivation

The Trial 021 geometry audit localised the remaining residual downstream of
the fence.  A published ADREA-HF simulation of the same trial reports that
partially blocked fence cells combined with a one-equation turbulence closure
gave useful concentration-time-history comparisons, while still
underpredicting dose.  This candidate therefore tests the missing turbulence
state directly rather than changing a dose or a receiver operator.

## Fixed physical inputs

The closure uses the reported 10 m sonic turbulence intensities measured for
the trial: streamwise 15.7%, crosswind 10.1%, vertical 8.0%, each normalised
by the stated 3.4 m/s main-record speed.  It gives the initial local TKE

`k = 0.5 U10^2 (Iu^2 + Iv^2 + Iw^2) = 0.238425 m2/s2`.

The mixing length is `0.2 Hwall = 1.0 m`.  Wall production, resolved shear
production, and standard one-equation length-scale dissipation advance that
state locally.  The resulting scalar diffusivity is applied through the
existing wall-respecting conservative flux operator.  The former uniform
2.5 m2/s horizontal diffusivity is replaced rather than added to, preventing
an unphysical double count.  No gas dose, sensor identity, arrival, peak, or
time-history value enters this candidate.

## Complete 600 s result

| metric | baseline `trans02` | obstacle-TKE | change |
| --- | ---: | ---: | ---: |
| all-positive dose MAPE | 25.796% | 29.116% | +3.320 pp |
| runtime including audit | 50.90 s | 70.76 s | +19.86 s |
| maximum TKE | — | 2.921 m2/s2 | — |
| maximum TKE diffusivity | — | 1.337 m2/s | — |
| species/mass/momentum ledger | passed | passed | — |

The candidate improves only the first lee 150 m (35.637% to 34.286%) and
the lee 6.4 m receivers (38.515% to 36.242%).  It degrades the fence sector
(14.393% to 19.573%), all lee receivers (29.842% to 32.502%), and the far
lee group (34.887% to 45.187%).  It fails the all-group promotion gate and is
**rejected**.

## Interpretation

This falsifies one narrow hypothesis: replacing the uniform effective
diffusivity with a locally generated, measured-intensity TKE state is not
sufficient.  It does not falsify the CFD literature's turbulence mechanism.
The shallow model still lacks the jointly transported vertical momentum,
pressure/recovery, and anisotropic TKE fluxes that couple a fence-top shear
layer to the ground-loaded dense current.  A coefficient sweep would be
receiver-fitting without an independent turbulence-length-scale measurement,
so it is not performed.

## Reproduction

```powershell
& .\.venv\Scripts\python.exe tools\run_ti021_obstacle_tke_candidate.py `
  --output outputs\ti021-obstacle-tke-sonic-nofit-600s-2026-10-26.json

& .\.venv\Scripts\python.exe tools\audit_ti021_geometry_residual.py `
  --prediction outputs\ti021-obstacle-tke-sonic-nofit-600s-2026-10-26.json `
  --output outputs\ti021-geometry-residual-audit-obstacle-tke-2026-10-26.json
```
