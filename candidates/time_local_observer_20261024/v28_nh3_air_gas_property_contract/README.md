# v28 — NH3–air gas-property and source contract

This candidate is a **gas-only property adapter**, not a release source,
phase-flash model, dispersion model, receptor model, or validation result.

## What it returns

For `NH3` and dry `air` mass fractions that sum exactly to one, it returns
`rho`, `R`, `cp`, `cv`, species-based `h` increment, and `u` increment in SI:

- `T`: K; `p`: Pa; mass density: kg/m³; `h,u`: J/kg; `cp,cv,R`: J/(kg K).
- Energy reference: each species has `h(298.15 K)=0`; therefore
  `u_mix=h_mix-R_mix*(T-298.15 K)`.  The audit compares **enthalpy increments**
  rather than absolute enthalpy zeros.
- Mixture rule: calorically ideal gas, mass-weighted species heat capacities,
  and `rho=p/(R_mix*T)`.  It is explicitly an approximation.

The permitted input envelope is **298.15–500 K**, **50–1000 kPa**, declared dry
gas only.  Below this range, above it, or near the pure-NH3 saturation screen,
the adapter rejects instead of extrapolating.

## Library and reference boundary

The installed [CoolProp 8.0 documentation](https://coolprop.org/fluid_properties/Mixtures.html)
states that mixture calculations require binary interaction parameters.  The
installed HEOS backend cannot instantiate `Ammonia&Air` (nor ammonia with the
air components), so this code never portrays a direct NH3–air mixture EOS as
available.  Pure ammonia HEOS is used only as an independent nonideal
reference.  Ideal-gas NH3 `cp(T)` and enthalpy increments use the public
[NIST SRD 69 / Chase Shomate data](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7664417&Mask=3FB7)
over its published 298–1400 K interval.

## Explicit phase/source rejection

`declared_source_phase != gas`, liquid, aerosol, water, or ice flags are each
rejected.  No mass, enthalpy, or phase fraction is silently converted.  The
subcritical screen requires `p_NH3 < 0.8 p_sat,pure_NH3`; it is a conservative
pure-fluid screen, **not** NH3–air VLE.

## Audit

`check_nh3_air_gas_properties.py` records:

1. pure-NH3 ideal-gas versus HEOS comparisons of `rho`, `cp`, and enthalpy
   increments;
2. the direct NH3–air backend availability probe;
3. composition limits and `h-u=R(T-Tref)` / `cp-cv=R` identities;
4. all source/phase rejection paths.

Passing those tests qualifies only this bounded property-comparison layer.
