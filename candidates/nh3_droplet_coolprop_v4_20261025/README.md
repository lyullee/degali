# v4 subcooled flash-to-droplet interface

This snapshot isolates the thermodynamic interface before implementing a new
finite-time warm-saturated flash-cooling model. Liquid NH3 is `h_l,rho_l,cp_l`
at `(T,Pambient)`, with Laplace pressure explicitly neglected; vapour is
`h_v(T,Psat(T))` on the same CoolProp reference. At 230 K/1 atm this gives
`h_l=150675.954 J/kg`, not saturated `150640.421 J/kg` (difference
35.533 J/kg). Thus a strict flash bridge must carry liquid pressure state.

`Pambient-Psat(T)` must exceed an explicit `minimum_subcooling_pressure_Pa`
(100 Pa in fixtures). This is an admission criterion, not a temperature nudge
or a claim of physical stability. A mathematically saturated flash entry is
withheld as requiring a coupled implicit flash-cooling/evaporation treatment.
No all-vapour conversion is performed.

The coupled saturated-entry extension must solve final T and evaporated mass
together with flash energy, film heat/mass transfer and an explicit phase
boundary, then be compared to primary evidence. It is not implemented here.
