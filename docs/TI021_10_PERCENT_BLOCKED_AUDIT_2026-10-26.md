# TI021 <=10% 600 s dose-MAPE blocked audit — 2026-10-26

## Decision question

Can the active target be reached now: a full 600 s, no-receiver-fit TI021
prediction with positive-sensor dose MAPE <=10%, conserved mass/species/
momentum, and no degraded height or distance group?

**Decision: no.** The target is not met, and the remaining uncertainty cannot
be resolved by another permissible coefficient sweep of the local shallow
model.  The goal must remain unachieved until independent experimental input
or an independently validated coupled 3-D flow solution is supplied.

## Requirement-by-requirement evidence

| active-goal requirement | current evidence | status |
| --- | --- | --- |
| 600 s all-positive dose MAPE <=10% | lowest retained experimental hybrid is 25.796% over 84 positive sensors | not met |
| no sensor dose multiplier or sensor-specific fit | latest candidates use only source, wall, and meteorological inputs; no receiver gain is present | met for each candidate, but does not repair accuracy |
| obstacle front/top/side physics | finite-height wall flux, tangential bypass, two-path wall state, blocked-face state, and multilayer wall transport exist; their no-fit candidates are rejected below | partially represented, not accurate enough |
| wake/residence and vertical observation | conservative reservoirs, age states, multilayer transport, and TKE closure exist; no admissible candidate improves all groups | not met |
| mass/species/momentum conservation | latest vector, blocked-face, and TKE candidates close their stated ledgers | met, but not sufficient |
| full 600 s replay and group gate | every cited candidate is a complete 600 s run; none passes all groups and the <=10% target | not met |

## Falsified no-fit directions

| physical change | full 600 s dose MAPE | decision |
| --- | ---: | --- |
| current lowest experimental single-layer hybrid (`trans02`) | 25.796% | screening reference only |
| digitised mast full-vector replay | 26.072% | reject: low level/near/far groups regress |
| uniform fence-front stagnation | 28.907% | reject |
| sonic-intensity obstacle one-equation TKE | 29.116% | reject: all and lee groups regress |
| single-layer conserved `blocked_face_flux` split | 35.196% | reject |
| four-layer height-resolved wall transport | 57.303% | reject |
| resolved 5 m local field | 85.896% | reject |
| resolved 2.5 m local field | 86.543% | reject |

The TKE candidate is important because its initial condition was fixed by the
trial's reported 10 m sonic intensity tensor, not by concentration data.  It
closed conservation but reached only a 1.337 m2/s maximum scalar eddy
diffusivity and worsened the global score; this rules out replacing the
uniform effective diffusivity with that local scalar TKE closure.

## Why another allowed local sweep is not meaningful progress

The published Trial 021 description establishes a 2,050 m3 R12/N2 cloud in a
14 m, flexible PVC-sided container whose walls were dropped for an
instantaneous release.  It does not supply the curtain-collapse chronology,
the original sonic tapes, a wall-resolved turbulent stress/length-scale
history, or complete digital concentration time series.  The public data
sheet supplies integrated dose/timing reductions and scan graphs, but not the
independent turbulence field required to choose a pressure-recovery/TKE-flux
closure.

The remaining model change would be a coupled, variable-density 3-D
momentum/TKE solve with partial-volume fence cells, vertical pressure recovery,
and a scalar-flux model.  This is a different model class from the fast
layer solver; with the available data it cannot be selected or demonstrated to
meet <=10% without using the measured gas histories as calibration targets.
Claiming a success from a coefficient sweep would violate the active goal.

## External state required to resume toward the target

At least one of the following is needed:

1. the Trial 021 original sonic and gas time-series tapes, with shared clock,
   calibration, sampling, and uncertainty metadata;
2. a documented curtain-collapse/release chronology and wall-resolved source
   momentum/energy boundary; or
3. an independent ADREA-HF/CFD data package for Trial 021 containing the
   validated partial-cell resistance and turbulence boundary conditions.

With one of these inputs, the next candidate must be a full 2.5 m or finer
coupled 3-D inner domain with an energy and three-momentum interface to its
outer continuation, assessed against fixed receiver histories rather than
reduced dose alone.

## Reproducible current evidence

- `docs/TI021_10_PERCENT_FEASIBILITY_AUDIT_2026-10-26.md`
- `docs/TI021_GEOMETRY_RESIDUAL_AUDIT_2026-10-26.md`
- `docs/TI021_OBSTACLE_TKE_REJECTION_2026-10-26.md`
- `outputs/ti021-elevated-sweep-2026-10-19/trans02.json`
- `outputs/ti021-obstacle-tke-sonic-nofit-600s-2026-10-26.json`
- `outputs/ti021-blocked-face-overwall-wake-2026-10-26.json`
