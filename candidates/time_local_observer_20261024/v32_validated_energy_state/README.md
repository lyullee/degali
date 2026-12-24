# v32 — validated energy-state wrapper

v32 leaves v31 intact and wraps it with a strict supplied-energy contract.
`rhoE=None` means explicit initialisation from `(T,Y,contract)`; supplied
energy must have matching shape, finite values, the exact contract fingerprint,
and reconstruct the supplied `(T,Y)` within the recorded tolerance. Outputs
are checked again before return.

The diagnostic pressure must remain within 50 kPa–1 MPa and is screened against
the **pure NH3** saturation pressure. These are rejection policies for this
ideal-gas substep, not an NH3-air VLE result. Any later flow/gravity module must
provide conservative `rho,rho_u,rhoE,rhoY`, an EOS pressure flux and gravity
source; none is implemented here.
