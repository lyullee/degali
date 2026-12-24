# TI021 species-flux interface audit — 2026-10-26

## Purpose

This audit tests whether the resolved-inner x-plane can be coupled to an
outer finite-volume scalar calculation without treating ambient carrier flow
as released dense-gas mixture.  It is an implementation and applicability
check, not a validation claim.

## Conserved donor facts

The regenerated 5 m, 600 s inner calculation writes
`outputs/ti021-binary-local600s-ri5-material-state-2026-10-26/ti021-inner-handoff.h5`.
It completed its internal gates in 184.521 s and contains 4,801 uniformly
spaced frames.  Each face sample now retains density, R12 mass fraction,
temperature, normal/lateral/vertical velocity and a fluid-face mask.

Integrating the exported face fields over the common 600 s clock gives:

| Quantity | Integrated value |
| --- | ---: |
| Signed species flux | 3,295.3334 kg |
| Positive species flux | 3,295.3334 kg |
| Positive advective species flux reconstructed from face state | 3,291.1689 kg |
| Total outward carrier mixture | 16,438,824.73 kg |
| Signed carrier mass anomaly | 2,501.9482 kg |
| Legacy marked-packet mixture | 1,432,385.48 kg |

84.32% of positive-species face cells have a species mass fraction below
`1e-6`; the median is `4.16e-12`.  The material at this plane is therefore
predominantly a dilute tracer embedded in ambient flow.  Constructing a
one-way gravity-current parcel from either the total carrier flow or the
positive signed carrier anomaly is not physically admissible.

## Implemented replacement

`Hdf5SpeciesFluxInletSource` in
`src/degali/addons/hdf5_dense_layer_interface.py` remaps the non-negative,
time-varying species flux conservatively to an outer scalar inlet.  Unlike the
marked dense-layer adapter, it exports kg m^-2 s^-1, retains z and crosswind
coordinates, and rejects reverse species flux because the scalar inlet API is
one way.  The adapter's overlap, time-integral, unit and inventory test is in
`tests/test_hdf5_dense_layer_packets.py`.

`tools/score_ti021_species_flux_outer_3d.py` uses the actual inner trace for
the 33 pre-plane sensors and this adapter for the other 112 sensors.  No
observation value is read during configuration or propagation.

## First 600 s result

`outputs/ti021-species-flux-outer-3d-600s-2026-10-26.json` reports:

| Check | Result |
| --- | ---: |
| HDF-to-outer injected species | 3,295.3334 kg |
| HDF/outer mass-ledger difference | 0 kg |
| Outer maximum species mass residual | `1.68e-11` kg |
| Complete 84-positive-sensor dose MAPE | 87.1502% |
| Inner 33-positive-sensor MAPE | 86.9363% |
| Outer 51-positive-sensor MAPE | 87.2886% |
| Candidate runtime | 28.82 s |

This rejects the potential-flow scalar continuation as a path to the 10%
target.  The failure is not mass loss at the interface: it is present before
the plane and remains in the outer model.  The 5 m inner grid maps many
0.4 m and 2.4 m receptors to the same vertical sampling state, while the
measured doses at those pairs differ by factors of several.  The outer scalar
path also intentionally omits variable-density buoyancy, separated wake and
turbulent residence-time physics.

## Consequence

The next candidate cannot be another packet scaling or observation-side
vertical correction.  It needs a vertically resolved, variable-density outer
continuation (or a validated reduced model derived from one) with a two-way
ambient/material interface.  Until then, the 26.149% dense-layer screening
score and this 87.150% state-conservative scalar score remain experimental,
not quantitative validation results.
