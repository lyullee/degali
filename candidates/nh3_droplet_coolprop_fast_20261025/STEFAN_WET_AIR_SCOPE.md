# Stefan-flow and wet-air scope review

## What the inherited dry-air equation does contain

The unchanged v1 mass-transfer equation evaluates

`Y_s = (p_sat/P M_NH3) / ((p_sat/P) M_NH3 + (1-p_sat/P) M_air)`

and `B_M = Y_s/(1-Y_s)`, then uses

`m_dot = pi d rho_air D Sh ln(1+B_M)`.

Thus `ln(1+B_M) = -ln(1-Y_s)` is explicitly retained in the fast backend.
For the declared binary NH3--dry-air screening problem, this is the usual
Spalding mass-transfer logarithm (often called a Stefan-flow correction). It
is **not** newly introduced by the AbstractState performance backend.

## What it does not establish

- There is no independently solved gas-phase Stefan velocity field.
- The heat-transfer term remains `pi d k Nu (T_air-T_surface)`; no separately
  validated Stefan heat-transfer correction or coupled heat/mass film closure
  is claimed.
- `D_NH3-air` is a user-declared reference scaled by `T^1.75/P`, with a 20%
  declared scenario uncertainty. It is not an NH3--humid-air measurement.
- RH must equal zero. Any humidity, NH3-water absorption, aqueous ammonia,
  fog/aerosol formation, water condensation, or multicomponent diffusion is
  fail-closed as `WITHHELD_WET_AIR_NH3_ABSORPTION_FOG_UNIMPLEMENTED`.
- It remains one isolated spherical droplet in prescribed ambient air, not a
  spray, plume, PSS, or receptor-field model.

## Resulting use statement

The candidate may be described only as a **dry-air, binary-film, isolated
droplet screening calculation with a retained Spalding mass logarithm**.
It must not be called a validated wet-air ammonia release model, a complete
Stefan heat-and-mass-transfer closure, or a field validation result.
