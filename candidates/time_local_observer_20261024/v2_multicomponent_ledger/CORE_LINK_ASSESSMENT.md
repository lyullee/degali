# DEGALI dense-gas core linkage assessment

## What can be reused after a physical receiving-state closure exists

The existing DEGALI downwind core has explicit density-difference, gravity
spreading and entrainment relationships. In the dense phase, it evolves the
effective half-width, `rho*u*H` mass flux and thermal moment; lateral spreading
is delegated to a closure and entrainment is proportional to
`rho_a*kappa*u_star/phi(Ri)`. The Gaussian phase retains the mass-flux and
thermal-moment states and uses the same stability-suppressed entrainment.

Local code evidence: [downwind state definitions](../../../src/degali/core/downwind.py),
[dense-phase derivatives](../../../src/degali/core/downwind.py),
[Gaussian-phase derivatives](../../../src/degali/core/downwind.py), and
[observer source collection](../../../src/degali/core/observer.py).

This is consistent with the documented scope of DEGADIS: ground-level,
zero-momentum dense clouds on flat, unobstructed terrain, with gravity-driven
flow and entrainment. It is not a direct model for a pressurised NH3 jet or
an obstacle field. See the [EPA DEGADIS model description](https://www.epa.gov/scram/air-quality-dispersion-modeling-alternative-models).

## Missing interface: why this ledger cannot call the core yet

The time-local ledger intentionally has only component inventories and a legacy
reference-heat integral. It cannot form the DEGALI source state required by
`TransientRun._seed_plume`: equivalent release rate, half-width, initial
vertical/crosswind widths, concentration, and layer density. In particular it
cannot calculate `rho`, density slope, Richardson number or `phi(Ri)` without
a receiving thermodynamic mixing closure and a defensible conversion from the
legacy heat reference to that closure's energy datum.

The original transient implementation also uses a global terminal handoff
(`aleph`, `rmax`) to define observer kinematics. Reusing its `Downwind`
derivatives directly therefore does not make the time-local packet ledger a
causal transient gravity-current solver.

## Required next equations and tests before any linkage

1. Define a conserving receiving state `(m_NH3, m_dry_air, m_water, E_ref,
   momentum/area, geometry)` and a single documented thermal datum.
2. Use an EOS/mixing calculation to recover local `rho`, temperature, phase
   policy and density difference; do not infer them from legacy `H` alone.
3. Specify packet/observer momentum and a time-local geometry-to-width mapping.
4. Couple transport to a causal, local version of the dense and Gaussian
   downwind state equations; retain source-to-packet-to-domain mass and energy
   ledgers.
5. Verify steady-limit regression, prefix causality, mass/energy closure,
   grid/packet convergence, then independent dynamic NH3 data.

Until these steps are complete, the candidate is an input/ledger adapter only.
