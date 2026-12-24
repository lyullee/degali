# v33 — conservative-flow / gravity interface demonstrator

This limited periodic 1-D Euler candidate evolves `rho,rho*u,rhoE,rhoY_NH3`
with a Rusanov flux and reconstructs temperature from v31's NASA calorics.
It tests uniform flow, acoustic conservation and a composition contact; any
contact pressure defect is retained. A separate discrete hydrostatic residual
checks `dp/dx=rho*g`; it is not a gravity time integrator. No diffusion,
turbulence, drag, source or multiphase physics is included.
