# Exact-saturated-entry finite-carrier reference: equations and limits

## Purpose

This candidate closes an exact `T_sat(P)` ammonia-liquid entry without changing
the flash temperature.  It is a single spherical unit droplet with an
**explicitly supplied** finite dry-air mass.  A flash bin can be admitted only
when its liquid mass/enthalpy ledger is saturated at the stated pressure and a
separate carrier-air allocation per unit droplet is supplied.  The adapter
does not derive carrier air from heat, liquid mass, an entrainment relation, or
the source's primary vapour.

It is a conservative screening/reference calculation, not a nozzle-flash,
two-phase jet, plume, receptor, or field-validation model.  It is not the
first finite-air/two-temperature aerosol formulation: Kukkonen et al., HSE
AEA/CS/HSE R1003/R (1993), *Aerosol Cloud Dispersion and the Suitability of
the Homogeneous Equilibrium Approximation*, explicitly compares finite-air
aerosol evolution with HE behaviour.  The appropriate contribution claim here
is only a narrowly scoped NH3 ledger implementation and numerical control.

## Coordinate and balances

Let `m0` be the initial unit-droplet liquid mass, `m_g0` the explicitly
allocated initial flash-primary-vapour mass, and `x = m_NH3,generated/m0`,
the **additional evaporated-liquid fraction excluding primary vapour**.
Then `m_l=m0(1-x)`, total NH3 vapour is `m_g0+m0x`, and dry-air mass `m_a` is
constant.  With interfacial NH3 enthalpy `h_v,s`, liquid enthalpy `h_l`, liquid
heat capacity `c_p,l`, interphase heat rate `Q`, and mass rate `mdot`, the
liquid balance in released-fraction coordinates is

```
dt/dx    = m0 / mdot
dT_l/dx = [Q/mdot - (h_v,s - h_l)] / [(1-x) c_p,l]
```

The gas caloric ledger is additive only:

```
H_g = m_a h_air,ref(T_g) + (m_g0+m0 x) h_NH3,LP-ref(T_g)
dT_g/dx = m0 [h_v,s - h_NH3,LP-ref(T_g) - Q/mdot]
           / [m_a cp_air,ref(T_g) + (m_g0+m0 x) cp_NH3,LP-ref(T_g)]
```

For a flash handoff, the initial common gas temperature is solved from
`m_a h_air,ref(T_air,input)+E_primary` rather than assigning primary vapour a
new 300 K enthalpy.  The same `Q` and `m_dot h_v,s` therefore occur with
opposite signs in liquid and gas ledgers.  The reported total enthalpy residual
is calculated from the independently re-evaluated endpoint state, not set to
zero.

## Exact saturated endpoint

At `T_l=T_sat(P)`, the surface NH3 fraction is unity and the elementary
Spalding mass-transfer expression is singular.  The candidate uses only the
analytic endpoint limits for this declared closure:

```
(1/mdot)|x=0 = 0
(Q/mdot)|x=0 = 0
```

This is a derivative at `x=0`, not a solved finite temperature jump.  `T_l`
starts exactly at `T_sat(P)` and then evolves continuously below it at finite
`x` with positive elapsed time; no temperature nudge, source enthalpy reset,
phase clipping, or forced all-vapour conversion is used.  Once subcooled, the
usual finite mass-transfer relation is evaluated.  If the finite gas bulk
reaches its surface saturation fraction, the trajectory is withheld rather
than converted to condensation.

This surface-direction condition is not enough to establish that the finite
bulk gas itself is thermodynamically admissible.  At initialization and before
each transfer evaluation, the candidate separately requires the ideal-mixture
screening partial pressure `p_NH3,bulk <= Psat_NH3(T_g)`.  A violation is
reported as `WITHHELD_BULK_GAS_SUPERSATURATION`; it is not repaired by raising
`T_g`, deleting primary vapour, clipping mass, or passing an invalid mixture to
a gas-only recipient.  Condensation/opposite-direction transfer requires a
separate closure and is outside scope.

## Constitutive choices

The no-slip isolated-drop limit (`Sh=Nu=2`) and Spalding logarithm follow the
isolated-droplet framework of Abramzon and Sirignano, *International Journal
of Heat and Mass Transfer* 32 (1989), 1605–1618,
<https://doi.org/10.1016/0017-9310(89)90043-4>.  CoolProp pure-NH3 liquid and
surface-vapour states supply `h_l`, `c_p,l`, `rho_l`, `h_v,s`, and `P_sat`.

The NH3 gas caloric function is evaluated at a declared 100 Pa **low-pressure
pure-NH3 reference**, and air uses a declared pure-dry-air caloric reference at
the model pressure.  These are not called ideal-gas enthalpy or exact mixture
properties.  The transfer density is separately an ideal-mixture
approximation.  A true NH3--air mixture EOS/VLE/fugacity model is not supplied;
NIST REFPROP documents mixture-property and fugacity capabilities separately:
<https://pages.nist.gov/REFPROP-docs/>.

R1003 also requires agreement in the limit of very large heat- and
mass-transfer coefficients before comparing a two-temperature aerosol
calculation with HE.  The candidate consequently exposes independent positive
heat- and mass-transfer multipliers for a forthcoming HE-limit numerical
control.  Passing such a control will verify only the coded limiting behaviour;
it is not single-phase field validation or independent ammonia validation.

## Explicit exclusions

- no carrier-air allocation or entrainment prediction;
- no source primary-vapour mixing or gas-only PSS handoff;
- no wet air, NH3 absorption, aerosol/fog, condensation, or rainout;
- no pressure-wave, fixed-volume, nozzle, or two-phase near-field solution;
- no slip, spray interaction, breakup/coalescence, geometry, plume, receptor,
  or external physical-validation claim.

The released-fraction integrator has an explicit finite-extinction pathway,
not a hidden `x=0.95` cutoff.  Before invoking it, the model classifies the
declared dry HE endpoint.  A liquid-retaining HE solution takes priority and
blocks extinction.  Only an undersaturated all-gas HE branch can enter the
tail.  Starting at a declared residual liquid fraction `epsilon`, it evaluates
the local asymptotic `mdot=B(1-x)^(1/3)` and reports
`dt_tail=3*m0*epsilon^(2/3)/(2B)`, the residual liquid mass, and the all-gas
energy-root temperature.  The final gas is static only because this candidate
contains no post-extinction entrainment, heating, or pressure dynamics.

This is a conservation-audited numerical phase transition, not validation of
the complete evaporation physics.  Tail-threshold refinement is mandatory for
any use.  The R1003 monodisperse 10, 100, and 1000 µm-radius comparison
families still need matched inputs and independent validation before they can
be used as evidence.  An all-vapour branch with gas supersaturation, an
ambiguous HE branch, or a tail that crosses the requested time horizon is
withheld rather than mass-clipped or relabelled as a completed trajectory.

## Preserved external NH3-droplet comparison candidate — not validation

Leang, *Investigation of Droplet Evaporation Characteristics of Conventional
and Carbon-Neutral Transportation Fuels under Various Temperature and Pressure
Conditions* (Hokkaido University doctoral-thesis summary, 2025), reports NH3
single-droplet experiments and a natural-convection calculation at `Pamb=0.95
MPa`, with ambient temperatures 298–673 K.  Its rendered Figure 6 reports
normalised `D²/D0²` against `t/D0²` and uses a 95-vol% lifetime indicator; it
is not a 95-mass% metric.  The source summary describes experiment as a solid
line and natural-convection calculation as a dashed line.  Source:
<https://eprints.lib.hokudai.ac.jp/repo/huscap/all/95170/Leang_So_Khuong_summary.pdf>.

It is preserved only as a future independent-comparison candidate.  No values
have been digitised from the plot and it supplies no admitted direct benchmark
for this candidate: initial NH3 droplet diameter, actual initial droplet
temperature, experimental uncertainty, and complete gas conditions have not
been extracted into a reproducible ledger.  The 500 ±15% µm dimension stated
elsewhere in the summary belongs to the HVO apparatus and is not reused as an
NH3 initial diameter.  The present low-pressure, no-slip screen also does not
match 0.95 MPa natural convection.  Therefore no error, calibration, or
physical-validation statement is derived from this source.

The existing 4 × 2,400-bin flash ledger can therefore be admitted only after
each bin is paired with an actual, external carrier-air allocation and a
declared unit-droplet diameter/multiplicity.  The flash primary-vapour mass and
enthalpy must also be allocated consistently over that multiplicity; captured
route changes alter the multiplicity and cannot silently reuse it. Exact
saturation no longer causes automatic rejection, but no missing carrier or
primary-vapour information is created.

## Candidate-internal diameter similarity and extinction control

For the declared no-slip limit (`Sh=Nu=2`), fixed air/liquid and primary-
vapour/liquid mass ratios make `m0` proportional to `d0^3` while the transfer
rate and heat rate are proportional to `d0`. Thus this candidate's internal
time coordinate scales as `d0^2`. It is a regression property of the closure,
not a natural-convection, drag, ventilation, breakup, coalescence, or
entrainment scale-up law. A component test must compare actual recovered
liquid-extinction events, rather than equal early values of `t/d0^2`.

A long-horizon extinction control is distinct from a 600 s release window:
liquid still present at that horizon remains liquid and is never forced to
zero. Conversely, a `LIQUID_RETAINING_HE` phase-guard control must reject a
tail before any residual liquid can be converted. Passing either control is
not external validation or a production recipient handoff.

## Bounded integration candidate

The separately frozen bounded-integration candidate changes neither the
transfer equations nor the phase architecture. It retains the last accepted
released-fraction state and, when an explicit DOP853 *trial* stage exits a
property domain, restarts only that unaccepted local step with a declared
smaller cap. The accepted state, failed stage, cap sequence, retry limit, and
RHS budget are emitted as audit data. There is no temperature clipping,
temperature nudge, mass clipping, or restart from `x=0`.

A property boundary is reported only when it occurs at an accepted state or at
an in-domain dense-output event root. A trial-stage exception by itself is
numerical-domain evidence, not a physical claim that the liquid reached a
triple-point or saturation boundary. A log-`(T_l-T_triple)` Radau calculation
is retained only as an independent numerical control. Neither integrator is a
new physical model or external validation.
