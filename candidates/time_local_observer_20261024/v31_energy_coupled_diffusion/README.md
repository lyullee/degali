# v31 — energy-coupled diffusion substep

v31 is a conservative constant-density, zero-bulk-velocity **substep**. It
updates `rho*Y_NH3` with opposing Fick fluxes and `rho*e` with the same-face
species enthalpy flux `sum(h_i(T_face) J_i)`. It then inverts the shared NASA7
species internal-energy mixture relation to obtain `T`. The returned pressure
is only `rho Rmix(Y) T` diagnostic data; it is not constrained, corrected, or
claimed to be a pressure/momentum/buoyancy solution.

The NASA7 NH3/N2/O2/Ar entries and their 200–1000 K validity are shared with
v29. The default diffusion coefficient remains an unqualified numerical
benchmark. The audit checks analytic composition diffusion across space/time,
local stored-energy reconstruction, closed ledgers, reference-shift invariance,
temperature-root range, positivity and phase/source rejections.
