# TI021 10% dose-MAPE feasibility audit — 2026-10-26

## Scope

This is a no-fit feasibility audit for the active TI021 600 s cumulative-dose
goal.  It does not alter source mass, wind, turbulence, sensor values, or the
model score.  Its purpose is to separate a numerical representation limit
from a missing physical-input limit before more multi-hour 3-D runs are made.

## Current evidence

| Path | Full-horizon result | Decision |
|---|---:|---|
| Best single-layer hybrid (`trans02`) | 25.7959% dose MAPE | Experimental screening only; independent trace audit is early and too narrow |
| 5 m resolved inner, 36 positive local sensors | 85.8958% | Reject as a 10% candidate |
| 2.5 m resolved inner, 53 positive local sensors | 86.5432% | Reject as a 10% candidate |
| 3-D species-flux outer continuation, complete 84-positive set | 87.1502% | Reject; dilute ambient carrier is not a dense-current packet |

The exact 5 m resolved run does produce obstacle mechanisms: the saved final
field has vertical velocity from -0.910 to +1.427 m/s near the wall and five
lee cells with negative streamwise velocity (minimum -0.324 m/s).  Its mass,
continuity, momentum and thermodynamic-corrector gates pass.  It is therefore
not rejected because it lacks a numerical obstacle; it is rejected because
the predicted concentration field is far too dilute and its coarse vertical
sampling aliases physically distinct receptors.

## Receptor-identifiability bound

`tools/audit_ti021_resolved_receptor_identifiability.py` groups receptors that
receive identical stored concentration histories.  It then grants each group
one observation-derived diagnostic scale.  That scale is never used by a
solver, so the result is an optimistic representability lower bound only.

| Completed run | Positive sensors | Identical-history classes | Best class-scale lower bound |
|---|---:|---:|---:|
| Latest 5 m local resolved run | 36 | 25 | 14.3906% |
| Earlier 2.5 m local resolved run | 53 | 52 | 1.8460% |

At 5 m, sensors S001/S002 share exactly the same predicted dose
(77.03 vol%-s), while their observations are 1,832.0 and 364.936 vol%-s.
Even allowing this impossible class-specific scaling leaves 14.39% error.
The 5 m representation cannot meet the 10% target.  The 2.5 m grid removes
nearly all of this aliasing, so it is the minimum plausible spatial
resolution for a future physical candidate; nevertheless its actual no-fit
error remains 86.54%.

The auditable outputs are:

- `outputs/ti021-binary-local600s-ri5-material-state-identifiability-2026-10-26.json`
- `outputs/thorney-ti021-coarse-600s-dx2p5m-identifiability-2026-10-26.json`
- `outputs/ti021-binary-local600s-ri5-material-state-3d-audit-2026-10-26.json`

## Binding physical-input gap

The authoritative TI021 evidence reader explicitly marks the workbook
`release rate × release duration = 4,962 kg` value as a **mass proxy, not a
validated source**.  The completed 3-D runs use a geometry-derived initial
cloud with quiescent initial momentum because the experiment package does not
provide a validated time-resolved release mass, exit area/orientation,
velocity or thermodynamic state.  The 3-D runs need a global diagnostic scale
of 4.15--4.94 merely to approach their own local observations, but applying
that scale would be prohibited observation-driven source calibration.

Consequently, no additional wall-capture coefficient, source scalar, or
receiver-side vertical adjustment can honestly supply the missing physics.
A new 2.5 m (or finer) full 145-sensor candidate is justified only after an
independent source package supplies, on the experiment clock:

1. released R12 mass or validated mass-flow history;
2. exit/initial-cloud geometry and direction; and
3. initial velocity, temperature/pressure (or a defensible source-energy
   model), plus uncertainty.

With those inputs, the next implementation is a 2.5 m resolved inner plus
two-way variable-density outer continuation that preserves species, mixture,
three momentum components and energy across all top/lateral/downstream
interfaces.  Until then, `MAPE <= 10%` is not evidenced by the available
TI021 data and must remain unachieved rather than being manufactured by a
sensor-derived correction.

## 2026-10-26 resolved-collapse isolation check

The preceding input statement must not be misread as an assertion that the
resolved solver has no gravity-current physics.  A separate no-fit 10 s
near-calm diagnostic was run with the TI021 report-scale initial cloud,
variable-density momentum, molecular transport, and both the imposed wind
profile and neutral surface-layer closure removed.  It does not read any
sensor value and is not a validation calculation:

- Initial and final R12 species masses were both **3,290.1158 kg**; the
  relative ledger residual was `2.61e-14`.
- After 10 s, **87.1%** of R12 was in the first 0--5 m cell layer and **98.9%**
  lay inside a 35 m horizontal radius; the 100% radius was below 49 m.
- The resolved field had horizontal velocities from -1.721 to 1.716 m/s and
  vertical velocities from -1.011 to 0.588 m/s.

The auditable result is
`outputs/ti021-resolved-nearcalm-collapse-10s-2026-10-26.json`.

This falsifies the narrow hypothesis that the 86% resolved-run error is caused
by absent gravity collapse.  The full-wind case instead turns the near-source
cloud past the 14--40 m receptors in 2.8--8.8 s, whereas the experiment's
5%-of-local-peak arrivals are 10--32 s and its reported departures occur
roughly 2--5 minutes later.  The missing discriminating mechanism is therefore
the coupled post-collapse residence/entrainment problem: pressure drag and
form resistance of the spreading head, shear-generated interface turbulence,
and the experiment-specific release/curtain-removal chronology.  The available
workbook does not contain a concentration time series or the latter chronology,
so a numerical coefficient fitted to the observed duration would be an
observation-side calibration, not an independently validated physical repair.

## Original Trial 021 data sheet recovered after the initial audit

The publicly available scanned Trial 021 data sheet was subsequently recovered
from ADMLC.  Its first summary page independently confirms the report-priority
inputs already held in the evidence reader: R12/N2 relative density 2.02,
10 m mean wind 3.9 m/s (3.8 m/s in the five-minute record immediately before
release), and a site-frame heading of -6.1 degrees.  Crucially, it classifies
the stability at release as **D/E**, rather than neutral.

The heading is not a solver-input defect: the resolved coordinate is
`q=-site_x`, so report -6.1 degrees maps to solver +6.1 degrees.  The
conversion is now explicit as
`TI021_REPORT_WIND_HEADING_RELATIVE_TO_ARRAY_DEG` and
`TI021_SOLVER_WIND_HEADING_RELATIVE_DEG`, with a regression assertion in the
preflight test.  This prevents a future sign change that would mirror the
plume across the array.

The stability finding is a real model-prior gap.  The current resolved path
uses a neutral Monin--Obukhov surface-layer mixing closure and an optional
local Ri damping sensitivity; neither is a complete D/E atmospheric boundary
layer closure.  The next defensible physical implementation is therefore a
stability-aware inflow and turbulence closure constrained by the recovered
temperature/wind-gradient record, followed by a new no-fit full 600 s 2.5 m
run.  It must be selected from the meteorological record, not from dose error.

The same sheet supplies three inputs that materially sharpen that next run:

- 10 m sonic-anemometer turbulence intensities are **15.7% streamwise, 10.1%
  crosswind, and 8.0% vertical** (normalised by a stated 3.4 m/s main-record
  U10).  The present deterministic neutral mean-flow/SGS treatment does not
  impose this measured velocity-fluctuation tensor.
- Gas/HGAS readings are concentrations of the released mixture in vol%, with
  an error band of the larger of 10% of reading and the standard-gas
  calibration error.  This is the appropriate uncertainty basis for a future
  concentration comparison; it does not license shifting individual sensor
  values to optimise MAPE.
- The sheet says the complete sonic analysis requires the original data tapes.
  Its graphs retain 0.6 s averages, but the workbook does not expose those
  meteorological/concentration time series.  They are recoverable only by
  digitising the scan (with an uncertainty manifest) or obtaining the tapes.

### First no-fit stable-boundary sensitivity

`StableMoninObukhovSurfaceLayerMixing` now implements the stable
`phi_m=1+5z/L` mean-profile and eddy-viscosity closure.  It derives u-star
from the independently measured U10, so enabling stability does not silently
change the 3.9 m/s reference wind.  The resolved solver accepts the closure
and its focused coupling/thermodynamic suite passes 29 tests.

The first 5 m, 10 s no-fit sensitivity used L=100 m strictly as a D/E
**mechanism screen**, not as a fitted TI021 value:

| Case | S001 peak time | S001 0--10 s dose | Conservation result |
| --- | ---: | ---: | --- |
| Neutral report-input control | 4.125 s | 46.183 vol%-s | passed |
| Stable L=100 m screen | 4.250 s | 46.775 vol%-s | passed |

The saved unscored files are
`outputs/ti021-neutral-report-input-10s-2026-10-26.json` and
`outputs/ti021-stable-de100m-10s-2026-10-26.json`.  The shift is far smaller
than the 10--32 s observed initial arrivals and cannot account for the
multi-minute measured departures.  A full 600 s stable candidate is therefore
not promoted merely because it has a new closure: it needs a record-derived
L or resolved meteorological history, and the dominant next repair remains
the post-collapse head/front and wake-residence dynamics.

## Geometry-resolved residual and measured-vector falsification

The new receiver-geometry audit does not modify the fixed `trans02` prediction
or derive any coefficient from a receiver.  It finds a spatially specific
residual: the 22 fence-sector sensors have 14.39% dose MAPE, while the 62
lee-of-fence sensors have 29.84%.  The first 150 m in the lee has 35.64%, and
the lee 6.4 m receivers have 38.52%.  Thus a uniform fence-front slowdown is
not an admissible next repair; the existing uniform-stagnation full-event
candidate had already worsened the score.

One no-fit check replayed the same digitised mast series as a full time-varying
vector rather than direction-only forcing.  Its 600 s MAPE was 26.072%, versus
25.796% for the fixed-speed directional replay; the lee score likewise worsened
from 29.842% to 29.959%, and low-level lee receivers worsened by 1.729 points.
It is rejected.  Consequently, variable meteorological speed by itself is not
the missing downstream physical state.

The saved audit and rejected candidate are:

- `docs/TI021_GEOMETRY_RESIDUAL_AUDIT_2026-10-26.md`
- `outputs/ti021-geometry-residual-audit-trans02-2026-10-26.json`
- `outputs/ti021-measured-vector-trans02-600s-2026-10-26.json`

The remaining defensible implementation boundary is now precise: a
face-resolved state must keep blocked, actual above-wall, and tangential
side-bypass material as separate mass/species/momentum/age packets from the
finite-volume wall-face ledger.  The present single-layer
`blocked_face_flux` diagnostic collapses them into donor cells; when tested
as a conserved branch it produces 35.196% full-event MAPE and is rejected.
A four-layer, height-resolved wall solve already exists but is 57.303% in its
structural no-fit run.  A sub-grid face-state rewrite may make the split
representable, but it cannot be claimed as a route to <=10% until the missing
source chronology and turbulence/residence inputs above are independently
available.

## One-equation obstacle-TKE check

The Trial 021-specific ADREA-HF literature identifies partially blocked fence
cells and a one-equation turbulence closure as a relevant model family.  A
reduced, conservation-neutral TKE state was consequently added to the shallow
solver and initialized only from the reported 10 m sonic intensities.  The
one full no-fit candidate replaced the 2.5 m2/s uniform diffusivity with the
resulting wall-production/shear/dissipation diffusivity; it did not read a gas
receiver.  Its maximum TKE was 2.921 m2/s2 and maximum diffusivity 1.337
m2/s, but the full-event MAPE worsened from 25.796% to **29.116%**.  It is
rejected despite closing the mass/species/momentum ledgers.  The result and
exact physical inputs are recorded in
`docs/TI021_OBSTACLE_TKE_REJECTION_2026-10-26.md`.

This result closes another narrow path: local scalar TKE generation cannot be
substituted for a coupled vertical wake solution.  It does not justify a
receiver-derived TKE coefficient sweep.
