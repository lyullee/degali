# CoolProp NH3 droplet snapshot (2026-10-25)

This is a new snapshot; it does not modify `nh3_vapor_causal_receptor_20261025`.
It replaces the older fixed `rho/cp/Lv/p_sat/Tmin` synthetic droplet constants
with same-reference CoolProp saturated NH3 `rho_l,h_l,h_v,cp_l,p_sat(T)` at
every step.  The energy equation is inverted for `T_new`; no minimum-
temperature clipping is used.  `T<=T_triple`, `T>=T_critical`, wet air,
background NH3, and `p_sat>=P_ambient` fail closed.

The accepted screen is RH=0, 200--350 K, 0.8--2 bar air.  CoolProp calculates
air rho/cp/mu/k. NH3-air diffusivity is an explicit user input at a reference
state and is scaled as `T^1.75/P` by Fuller--Schettler--Giddings; its declared
uncertainty is carried in output (default 20%). This is a low-pressure
screening correlation, not a validated high-pressure/cryogenic-film law.
NIST TN 2279 notes broad diffusion uncertainty and particular difficulty for
small molecules including NH3: <https://doi.org/10.6028/NIST.TN.2279>.
The primary FSG correlation is Fuller, Schettler & Giddings (1966),
<https://doi.org/10.1021/ie50677a007>.

No source flash, breakup, capture/rainout, bin distribution, wet-air NH3
absorption/fog, or gas-to-PSS state is predicted.  The 2025 Fuel single-drop
paper is not used as a validation or direct parameter source for atmospheric
hazard conditions.

The next wet-air branch is intentionally deferred, not approximated by dry
air.  The relevant NH3-specific mechanism is simultaneous water condensation
and NH3 droplet evaporation/deposition: *A model for binary droplet
evaporation and condensation, and its application for ammonia droplets in
humid air*, Atmospheric Environment 26(9), 1573--1581 (1992),
<https://doi.org/10.1016/0960-1686(92)90057-R>.  Internal-diffusion effects
are separately treated by Vesala (1993), *On droplet evaporation in the
presence of a condensing substance*, Int. J. Heat Mass Transfer 36(3).  These
are implementation/validation requirements, not authority to treat this RH=0
candidate as humid-air capable.  Angelilli et al. (2022),
<https://doi.org/10.1103/PhysRevFluids.7.114301>, is a DNS comparison source
for evaporation/condensation mechanisms but its NH3/CH4/air configuration is
not an atmospheric-accident validation case.
