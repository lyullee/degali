# NH3 dry-air droplet candidate: physical basis and limits

## Scope and upstream boundary

This is the downstream evaporation candidate for the existing research-folder
`conservative_flash_partition_20261025.py`, not a second flash model.  The
`flash_entrained_bin` adapter accepts its explicit `entrained_liquid` ledger
row and uses a caller-prescribed diameter/multiplicity; captured liquid
remains on the separate pool/rainout route.  This code does **not** predict
capture fraction, jet breakup, droplet-size distribution, impact, rainout,
coalescence, water uptake or fog.  It never re-labels liquid NH3 as water.

Only a prescribed RH=0 dry-air ambient, zero background NH3 and `p_sat < P`
are admitted.  Wet-air and surface-boiling states fail closed because ammonia
water absorption/condensation and flashing require their own phase model.

## Equations implemented

For each supplied isolated droplet diameter `d`, the candidate uses

\[
Sh=2+0.6Re^{1/2}Sc^{1/3},\quad Nu=2+0.6Re^{1/2}Pr^{1/3},
\]
\[
B_M=(Y_{s,NH3}-Y_{\infty,NH3})/(1-Y_{s,NH3}),\quad
\dot m=\pi d\rho_gD_{NH3,g}Sh\ln(1+B_M),
\]
\[
Q=\pi d k_g Nu(T_\infty-T_d),\qquad m c_{p,l}\dot T_d=Q-\dot mL_v.
\]

The Ranz--Marshall isolated-drop correlations are the basis for the `Nu` and
`Sh` form; Abramzon--Sirignano is the relevant higher-fidelity framework for
Stefan-flow/film corrections, which is **not** claimed here.  The minimal
candidate uses a supplied surface vapour pressure and transport properties;
it does not assert a validated NH3 property correlation.  A recent NH3
single-droplet study reports strong evaporative cooling and approximate `d²`
behaviour under its high-pressure combustion-oriented conditions; it is not a
validation dataset for this ambient-hazard candidate.

Primary references:

- Ranz & Marshall (1952), *Evaporation from Drops*, Chem. Eng. Prog. 48,
  141--146 and 173--180. Bibliographic scan:
  <https://garfield.library.upenn.edu/classics1993/A1993LB49000001.pdf>
- Abramzon & Sirignano (1989), *Droplet vaporization model for spray combustion
  calculations*, Int. J. Heat Mass Transfer 32, 1605--1618,
  <https://doi.org/10.1016/0017-9310(89)90043-4>.
- *Investigation of single ammonia droplet evaporation characteristics under
  high temperature and pressure conditions* (2025), Fuel 399, 135600,
  <https://doi.org/10.1016/j.fuel.2025.135600>.

## Ledger and gas-to-PSS bridge

With `h_l=cp_l(T-T_ref)` and `h_v=h_l+L_v`, the emitted vapour uses the new
interface temperature each step.  The code closes
`E_liquid,0 + Q_ambient + W_thermostat = E_liquid + E_vapour`.

`legacy_gas_handoff` is deliberately ledger-only: it needs caller-supplied
carrier mass/enthalpy and a declared reference offset to form a legacy mixture
enthalpy.  The 2026-10-25 native reference-energy audit is recorded separately
as a legacy constant-cp versus forced-vapour-EOS *caloric discrepancy*.  That
discrepancy is not silently used as a reference offset; no constant offset can
make two caloric laws preserve both `T` and `H`.  It is not a concentration
error estimate and does not validate a PSS source state.

## Fixtures and claim boundary

`run_droplet_contract.py` has no-evaporation, heat-limited evaporation,
isothermal `d²` and timestep refinement, independent-bin mass/energy,
dry-air diameter/temperature support and explicit wet-air rejection, and
reference-bridge fixtures.  Passing them establishes only isolated-droplet
and ledger software behavior.  It does not validate a spray, aerosol, source
release, PSS concentration, sensor response or field experiment.
