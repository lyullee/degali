# v26 — Kapila-style non-conservative volume-fraction split

This is an isolated numerical diagnostic, not an NH3 release model, property
package, source handoff, dispersion solver, receptor model, or validation.

## Equation and discretisation

The state is `[alpha_1, m_1, m_2, rho*u, rho*E]`.  The two masses, mixture
momentum and mixture total energy use a conservative local Lax--Friedrichs
(Rusanov) face flux.  The volume fraction follows the mechanical-equilibrium
form

`D(alpha_1)/Dt + phi div(u) = 0`,

where, for caloric ideal gases,

`phi = alpha_1(1-alpha_1)(tau_2-tau_1)/(alpha_1*tau_1+(1-alpha_1)*tau_2)`

and `tau_i=1/(rho_i c_i^2)`.  It is implemented as

`alpha_t = -div(u alpha) + alpha div(u) - phi div(u)`.

The same acoustic face states used in the conservative flux provide `u_face`
for `div(u)`.  Thus a pure phase (`alpha=0` or `1`, `phi=0`) does not create a
spurious volume fraction merely because the velocity field has divergence.
There is no clipping, redistribution, mass correction, energy correction, or
post-processing repair.  Invalid states raise and are recorded as withheld.

## Literature boundary

Allaire, Clerc and Kokh (2002) present a diffuse-interface model for
*immiscible* compressible fluids and explain the use of phase mass, total
momentum/energy and volume fraction with an isobaric closure.  Kapila-style
mechanical-equilibrium formulations add the compressibility-weighted
non-conservative volume-fraction term used here.  Thornber, Groom and Youngs
(2018) address a different, miscible/viscous/diffusive compressible regime.
This candidate borrows only the idealised instantaneous mechanical-equilibrium
structure; it does not establish that assumption for ammonia--air.

Sources: [Allaire et al. (2002)](https://www.cmap.polytechnique.fr/~allaire/ack.pdf),
[Kapila-form equation reference](https://ir.cwi.nl/pub/17386/17386D.pdf), and
[Thornber et al. (2018)](https://arxiv.org/abs/1803.10502).

## Audit scope

`check_kapila_alpha_split.py` writes `kapila_alpha_split_audit.json` with:

- 12 static/moving, common-pressure, two-material contact tests;
- pure-material periodic acoustic tests at three grids, explicitly checking
  alpha invariance under velocity divergence;
- mixed acoustic and mixed pressure-difference stress tests.

Only the first two are narrow equation/property gates.  The latter two remain
stress tests and are not treated as validation even when finite.
