# v3 standard film-temperature correction

This snapshot corrects the v2 reversed `one_third` weighting.  It defines
`T_f=T_s+alpha(T_inf-T_s)`, with alpha=0 at the surface and alpha=1 in the
free stream.  The standard scenario is alpha=1/3.  Thus for Ts=200 K and
Tinf=260 K, Tfilm=220 K; the v2 reversed branch gave 240 K and must not be
reported as a standard 1/3-property result.

The definition follows the DPM property averaging convention documented in
ANSYS Fluent Theory Guide §12.5: <https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_th/flu_th_sec_dpm_prop_avrg.html>.
This is still a sensitivity form, not NH3-air film-model validation.

The event boundary remains a model support limit.  The liquid-support balance
diagnostic showing a dry-air heat-minus-latent balance without a liquid
equilibrium for certain ambient/D scenarios does not demonstrate freezing.
It is retained only to select fail-closed handling and numerical refinement.
