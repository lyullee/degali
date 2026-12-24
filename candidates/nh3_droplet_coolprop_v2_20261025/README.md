# Event-located CoolProp NH3 droplet v2

This is a new follow-up candidate; v1 is immutable. It treats a triple-bound
crossing, surface boiling and ambiguous energy inverse as **withheld events**.
The returned state is the last valid liquid state plus a narrow event bracket;
it is not a solid-phase result, complete evaporation result, or physical zero.

Film properties are an explicit sensitivity branch: ambient `T_g` or
`T_f=T_g+(T_d-T_g)/3`. Stefan correction is either `none` or a declared
Abramzon--Sirignano screening form. Both are model-form scenarios, not
validated NH3-air corrections. Diffusivity factors remain scenario variations,
not an empirical uncertainty distribution.

The energy inversion scans the entire liquid interval to require a single
bracket rather than assuming global monotonicity of saturated vapour enthalpy.
No wet-air, freezing, fog, source flash/capture, spray or field claim is made.
