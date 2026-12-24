# Separate candidate: phase-resolved NH3 flash, aerosol and pool pathway

This is an implementation gate, not a claim that the vapor-only local-PSS
candidate has aerosol capability.  The present gas-only pathway rejects
nonzero `fracv`, airborne liquid NH3 and captured liquid NH3.

## Minimal implementable chain

1. **Source flash module.**  Input must be source pressure, temperature,
   total NH3 mass, discharge geometry and a declared thermodynamic reference.
   Output must be an explicit vapour/liquid NH3 split, gas/droplet velocity,
   diameter distribution and mass/enthalpy residual.  It must never relabel
   liquid NH3 as water.
2. **Droplet population and exchange.**  Evolve NH3 liquid mass by bins with
   interphase heat/mass transfer against air plus water vapour; retain a
   per-bin phase/energy ledger.  A no-evaporation limit and an instant-flash
   limit must each be reproducible analytic/unit fixtures.
3. **Rainout/pool route.**  Deposited NH3 carries mass and enthalpy to an
   explicit pool/ground model.  Pool evaporation is a distinct source term;
   it cannot be silently added to airborne gas.  Include ground/water
   uptake only with an identified experimental boundary condition.
4. **Gas handoff.**  Only the residual gas NH3 plus dry air/water state is
   eligible for the gas-only causal PSS handoff, accompanied by conserved
   phase-resolved mass and energy ledgers.

## Required verification before field scoring

- Unit fixtures: pure-gas limit; no-evaporation liquid transport; closed
  adiabatic flash; isolated droplet heat/mass transfer; zero-rainout and
  all-rainout limits.  Every fixture must close total NH3 and enthalpy.
- Cross-code/experiment evidence: at least one phase-resolved NH3 release
  with measured source pressure/temperature/flow, vapour or droplet/rainout
  fraction, and time-resolved concentration.  The 2010 DIFFUSION buoyant-gas
  dataset is not sufficient unless its phase source ledger and raw sensor
  data are supplied.
- Coupled acceptance: source mass, airborne gas/liquid mass, deposited mass
  and total energy residuals; phase handoff timestamps; and the exact sensor
  averaging operator.  A satisfactory software ledger remains distinct from
  a validated receptor concentration field.

## Current status

`NOT_IMPLEMENTED_BY_VAPOR_LOCAL_PSS_CANDIDATE`.  This gate exists to make the
next physical model falsifiable and testable, not to permit a water/aerosol
substitution or an unsupported NH3 field calculation.
