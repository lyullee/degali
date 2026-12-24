# Multi-component compressible Rusanov baseline

This isolated candidate advances 1-D periodic conservative variables for a
calorically perfect ideal-gas mixture.  It adds pressure fluxes and velocity
change to the preceding sharp-translation test, but intentionally uses a
diffusive Rusanov face flux so its material-contact limitation remains
measurable rather than hidden.

The checker records three separate facts:

1. A uniform moving state is bitwise invariant.
2. Small periodic acoustic perturbations remain finite and globally conserve
   the stored variables across grid/time choices.
3. Equal-pressure contacts with different species/temperatures retain global
   conservation but develop pressure defects.  This is a failure gate, not a
   calibration target.

No clipping, composition repair or energy correction is used.  Consequently
this candidate cannot be used for ammonia concentration, arrival time,
receptor, dose, risk, source handoff or physical dense-gas claims.  A future
solver would need a justified multi-material EOS/contact formulation and
independent ammonia validation before it could progress beyond this diagnosis.
