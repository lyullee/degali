# v30 — NH3 / dry-air Fick transport contract

This is a **constant-density, diffusion-only numerical candidate**, not a
compressible release or dispersion solver.  NH3 is a mass fraction and dry air
is `1-Y_NH3`; it does not reuse v27's immiscible volume fraction.

`J_NH3=-rho*D*grad(Y_NH3)` and `J_air=-J_NH3`, so the species diffusion flux
sum is zero by construction.  The energy flux is explicitly
`q_h=h_NH3*J_NH3+h_air*J_air`.  The default `D=2e-5 m2/s` is labelled
`NO_EMPIRICAL_NH3_AIR_DIFFUSIVITY_EVIDENCE`: it is solely a numerical
benchmark, not a measured NH3-air coefficient or a calibration claim.

The checker executes a periodic sine-wave diffusion problem with its analytic
solution at three grids, checks species/total mass and energy-flux balances,
reference-shift invariance, positivity, unsupported phase/source rejection,
and an optional constant-density scalar advection call.  That latter call is
explicitly **not** a qualification of compressible advection, constant
pressure, turbulence, gravity, or buoyancy.
