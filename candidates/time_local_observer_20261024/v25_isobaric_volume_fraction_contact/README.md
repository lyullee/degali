# Isobaric volume-fraction contact candidate

This candidate reads two distinct five-equation literatures without importing
either model wholesale into ammonia-air dispersion.

- Allaire, Clerc and Kokh address **immiscible** compressible-fluid interfaces
  with phase masses, mixture momentum/energy and a volume fraction.  Their
  isobaric closure is designed to suppress interface pressure oscillations.
  [Author manuscript](https://www.cmap.polytechnique.fr/~allaire/ack.pdf), DOI
  10.1006/jcph.2002.7143.
- Thornber, Groom and Youngs address **miscible**, viscous and diffusive
  compressible flow using a quasi-conservative five-equation formulation.
  Its diffusion, viscosity and thermal-conduction assumptions are absent here.
  [arXiv record](https://arxiv.org/abs/1803.10502), DOI
  10.1016/j.jcp.2018.06.028.

The state has one material volume fraction plus two material masses, momentum
and total energy.  For caloric ideal gases the closure recovers common pressure
and retains separate material temperatures.  That removes the v24 constant-
pressure contact defect without pressure clipping or an untracked energy fix.

The implementation is not a complete five-equation solver: alpha uses only a
Rusanov scalar update, with no justified compression term.  It includes no
species diffusion, viscosity, thermal conduction, NH3-air EOS, NH3-water VLE
or absorption, source handoff, concentration observer or receptor model.  The
acoustic test is deliberately pure-material, so it does not validate a mixed
pressure-difference problem.  It must not be promoted to an NH3 solver.
