# v27 — contact-side HLLC phase transport

This isolated ideal-gas 1-D diagnostic is a response to v26's incompatibility:
a Rusanov mass flux diffused a moving material contact while the separately
diffused volume fraction could no longer represent the transported phase mass.

The total mass, momentum and energy use an HLLC Euler flux.  Phase mass fluxes
use the **same HLLC total mass flux** multiplied by the mass fraction from the
HLLC contact side.  Volume fraction transport uses that same contact-side,
contact-wave velocity.  The nonconservative pressure-equilibrium source is
then `D(alpha)/Dt + phi div(u)=0`, with the ideal-gas Kapila compressibility
factor.  There is no clipping, redistribution, or correction of any balance.

For a face classified as an equal-pressure/equal-velocity contact (relative
pressure tolerance `1e-6`, velocity tolerance `1e-6`),
the implementation takes the exact upwind contact flux directly.  This is a
flux branch, not a post-update repair: it removes an otherwise arbitrary
round-off sign at a stationary contact and is required for the stated
contact-preservation property.

This is deliberately not a complete five-equation Riemann solver: it is a
minimal test of whether a contact-consistent face choice can simultaneously
avoid phase-volume/mass incompatibility and preserve prescribed moving,
common-pressure contacts.  It cannot be promoted to NH3-air mixing, a release
source, a field solver, or receptor/risk calculation.

The audit includes the same 12 common-pressure contacts, pure-material
acoustics, mixed acoustics and a mixed pressure-jump numerical stress test.
Every invalid state is withheld rather than repaired.

Phase-volume/mass consistency is tested without modifying the state: an
exactly absent phase cannot carry more than `1e-12` of mixture density.  That
relative threshold only prevents binary round-off beside an exactly pure alpha
from being mislabelled as material; it does not zero, clip, redistribute, or
otherwise repair a phase mass.  A positive but arbitrarily small volume
fraction with positive mass remains a valid dilute mixed state.
