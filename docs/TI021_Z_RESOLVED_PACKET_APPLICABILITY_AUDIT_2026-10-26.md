# TI021 z-resolved packet applicability audit — 2026-10-26

## Decision

**Rejected as a 600 s dose-MAPE candidate before scoring.**  The new adapter
does retain the donor's vertical bins by exact `z × y` face overlap, but the
available one-way packet is not a valid input to a hydrostatic dense-layer
receiver.  Running it would convert a mostly species-free ambient carrier into
a shallow layer inventory.  That is a model-category error, not an error that
can be corrected by a dose factor or a numerical timestep.

## What was implemented and verified

`Hdf5MultilayerPacketSource` now maps donor mixture, species, and horizontal
momentum fluxes directly onto a fixed-z receiver grid; it does not collapse z
before injection.  The receiver accepts that resolved packet only when it is
configured with `vertical_layers > 1`.  All map operations use rectangular
overlaps and interval-exact linear-time integration.  The receiver keeps the
donor's z distribution during injection; it still does **not** evolve vertical
momentum or sensible enthalpy, and reports that limitation.

Regression coverage: 86 targeted tests passed (`test_hdf5_dense_layer_packets`,
`test_binary_mixture_handoff_plane_3d`, and `test_dense_layer_patch`).

## Applicability gate evidence

The original accepted 600 s donor,
`outputs/ti021-binary-local600s-ri5-packets-2026-10-17/ti021-inner-handoff.h5`,
integrates to:

| packet quantity | 600 s integral |
| --- | ---: |
| marked mixture carrier | 1,432,385.482 kg |
| species | 3,295.333 kg |
| species / marked carrier | 0.002301 |

When remapped into eight 5 m layers over 0–40 m, its first receiver step
failed the strict vertical positivity gate at 0 s (`min = -0.00439216`);
therefore it was not given a misleading MAPE score.

An alternative species-bearing upwind-carrier closure was also generated from
the same frozen 600 s resolved-inner configuration solely to test whether the
ambient-marking issue could be fixed locally.  The run completed all inner
conservation gates in 114.29 s, but its packet integral was worse:

| packet quantity | alternative closure |
| --- | ---: |
| marked mixture carrier | 8,482,638.601 kg |
| species | 3,295.333 kg |
| species / marked carrier | 0.0003885 |

That closure was rejected and is not retained in source.  It shows that the
resolved x-plane contains a dilute ambient-continuum flow rather than a
self-contained dense-current branch.  A single hydrostatic layer cannot carry
that continuum without a phase/category split.

## Consequence for the 10% goal

The z-resolved adapter is a valid infrastructure change, but it cannot produce
a valid TI021 full-event candidate from this donor.  The missing physics is a
**two-receiver handoff**: a density-current receiver for the high-density
branch and a 3-D dilute/ambient receiver for the remainder, including top and
lateral face exports and vertical momentum/enthalpy.  Reassigning the dilute
carrier to the dense-layer receiver would violate the stated physical scope;
discarding it would violate mass/species closure.  Thus the current single
layer + x-plane packet architecture has no defensible path to the requested
MAPE ≤ 10% through parameter search.

## Reproducibility

The rejected original-adapter execution used:

```powershell
& .\.venv\Scripts\python.exe tools\run_ti021_named_packet_candidate.py `
  --donor outputs\ti021-binary-local600s-ri5-packets-2026-10-17\ti021-inner-handoff.h5 `
  --interface-x-m 160 --baseline outputs\ti021-current-code-repro-s005-2026-10-19.json `
  --z-resolved --vertical-layers 8 --vertical-top-m 40 `
  --output outputs\ti021-zresolved-packet-interface160-l8-z40-600s-2026-10-26.json
```

It correctly stopped at the positivity gate rather than producing an invalid
600 s score.  The frozen-inner rerun used the same geometry/numerics as the
recorded `ri5` donor and wrote to
`outputs/ti021-binary-local600s-ri5-packets-v2-2026-10-26/`.
