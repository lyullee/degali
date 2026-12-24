# 2010 DIFFUSION NH3 field dataset: benchmark admissibility assessment

## Evidence located on 2026-10-25

The published description is Wannberg, Williams, Sawyer and Venedam (2010),
DOI `10.1175/2010JAMC2383.1`.  The EPA HERO record identifies it as a journal
article and states that it is **not public** and requires login to download.
The AMS article page was discoverable but rejected automated retrieval with
HTTP 403.  A DOE/SDRD final report is indexed by the University of North Texas
Digital Library and describes the experiments at NPTEC, Frenchman Flat, on
13, 15 and 16 February 2007.  Neither the EPA record nor the publicly indexed
paper/report page supplies a stable, machine-readable package for the per-PID
concentration and meteorology time series.

Sources:

- EPA HERO record: <https://heronetnext.epa.gov/reference/2010178/>
- AMS article landing page: <https://journals.ametsoc.org/view/journals/apme/49/9/2010jamc2383.1.xml>
- Indexed SDRD report: <https://digital.library.unt.edu/ark:/67531/metadc900317/m2/1/high_res_d/934686.pdf>

## What the public description supports

- Three gas classes were released: NH3 (buoyant), ethylene (neutral) and
  propylene (dense); stated rates span 1--20 kg/h.
- NH3 has five 5-min releases and five 20-min releases, intended as puff and
  plume cases.  The campaign has 32 releases, of which 30 yielded useful data.
- Measurements include concentration out to 100 m, nine meteorological stations
  on 100-m centres, and 36 PIDs arranged radially.  The article search record
  also describes 2-s wind samples used for a wind rose.
- The public statistical comparison uses the *highest PID-measured 2-min
  average at a distance* against a model-predicted centreline concentration.
  It is not evidence that the paper supplies a synchronized receptor-by-
  receptor `C(t)` series or a detector transfer function.

## Current admissibility decision

**Conditional reconnaissance/aggregate benchmark only; withheld for current
local-PSS receptor validation.**  The campaign is very useful as a low-wind,
buoyant-gas model-difficulty test, but it is not yet a qualified input for a
causal `C(t)` or detector score.

The present candidate is restricted to a declared NH3-vapour/dry-air/water
source ledger and uses a local native-PSS characteristic.  Its intended
transport representation retains dense-phase PSS state and is explicitly not a
global 2-D/3-D transient field.  By contrast, the DIFFUSION NH3 releases are
classified as buoyant and occur under low-wind, directionally variable
conditions.  That makes source-phase compatibility and the transition to
buoyant far-field transport decisive rather than a detail that can be repaired
by re-sampling the PIDs.  No liquid NH3/aerosol/water surrogate may be
introduced merely to make this case run.

## Required evidence before a scored run

1. Per-release source geometry, start/stop clock, rate history, source
   temperature/pressure, NH3 phase ledger, vapour fraction, and an explicit
   enthalpy/density reference.  If nonzero liquid NH3 occurs, route it through
   a separately qualified flash/pool/aerosol model or withhold the case.
2. Sensor coordinates and heights, raw/synchronized PID readings, PID
   calibration and cross-sensitivity, data quality flags, and the exact 2-min
   averaging/max-selection procedure.  A distance-wise maximum cannot be used
   as a causal receptor time series.
3. Wind speed/direction/temperature/humidity/roughness time series with height,
   clock synchronization and uncertainty.  Mean values and PGT class alone do
   not reproduce the low-wind directional variability.
4. A declared comparison operator.  Either reproduce the article's
   distance-wise maximum of 2-min averages as an *aggregate screening metric*,
   or compare synchronized sensor `C(t)` using the same sensor response and
   average window.  Do not mix the two.
5. A model-regime decision made before scoring: demonstrate that the
   source-to-local-PSS path is physically applicable to the selected
   gas-only NH3 release, or report the case as out-of-regime.  This candidate
   must not be presented as a validation of low-wind buoyant-plume meander,
   global cloud structure, or PID response.

## Practical next state

No request has been sent and no numerical score has been produced.  The
article tables can support an input-availability manifest and perhaps a
published aggregate check, but the dataset remains `withheld` for validation
until the five evidence groups above are locally available and hashable.
