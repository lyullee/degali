# Sharp material-contact verification candidate

## Why the shared Rusanov flux fails the stationary-contact test

The previous candidate stores only species partial masses, total momentum and
one total-energy field, then applies a diffuse Rusanov interface flux.  At a
contact with equal pressure and velocity but different ideal-gas `R`, `cv` and
temperature, numerical mixing creates a cell which is forced through one
homogeneous-mixture closure.  The conservative cell inventory can be exact
while that closure no longer gives the initial common pressure.  The preserved
diagnostic shows 0.653% and 1.571% pressure defects for the 250 K and 200 K
right-state verification contacts, respectively.

This is a numerical/closure interaction, not an NH3 experiment error and not
evidence for changing an EOS parameter.

## Candidate response

`sharp_contact_transport.py` retains constituent sub-volumes, densities and
temperatures instead of converting a contact cell to one homogeneous mixture.
For the intentionally narrow case of prescribed uniform periodic translation,
it integrates each material interval against every cell exactly.  It therefore
keeps mechanical pressure equilibrium and conserves each species mass,
momentum, internal energy and total energy to floating-point summation error.

`check_sharp_contact_transport.py` covers:

- stationary 200 K contact (bitwise unchanged);
- moving 250 K and 200 K contacts;
- 40, 80 and 160 cells at three non-integer CFL-equivalent translations;
- partial-volume closure, constituent pressure and all conserved totals.

## Non-transferable limits

This is not a replacement for the Gaussian or DEGADIS paths.  It has no
pressure-face flux, shock/acoustic dynamics, entrainment, gravity, actual NH3
EOS, NH3-water VLE, absorption, source handoff, concentration observer or
receptor/dose calculation.  Its result is a constructive proof that a sharp
interface representation can remove the *specific* contact defect without
pressure clipping or an untracked energy correction; it is not a validated
dense-gas solver.

Before any extension, an actual solver needs a justified multi-material EOS,
explicit composition/phase variables, face fluxes consistent with those
variables, boundary and gravity work, stability/positivity tests, and
independent ammonia data.
