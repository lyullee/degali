# Finite dry-carrier NH3 droplet screen

This is a separate candidate for an isolated, no-slip NH3 droplet in an
**explicitly supplied finite mass of dry air**.  Carrier air is not inferred
from a heat flux, entrainment relation, or atmospheric reservoir.  Water mass
is exactly zero by declaration.

The model evolves liquid mass/temperature, NH3 vapor mass, fixed dry-air mass,
and a common gas temperature.  The same interfacial mass flux and heat flux
are applied with opposite signs to liquid and gas enthalpy ledgers.  The gas is
an ideal NH3+dry-air caloric mixture at constant total pressure; the boundary
pressure work is implicit in using an isobaric enthalpy formulation and is not
resolved as pressure/volume dynamics.

`saturated_entry_finite_carrier_reference.py` is a separate, continuous
released-fraction reference for an **exact** `T_sat(P)` entry.  Its first
derivative uses the analytic `dt/dx = Q/mdot = 0` endpoint limit, so it does
not temperature-nudge a flash row.  It requires a separately supplied air
allocation per unit droplet and checks the flash liquid enthalpy.  It still
withholds bulk saturation/condensation and has no nozzle/pressure-wave claim.

The base candidate supports subcooled NH3 liquid, evaporation into an
undersaturated dry gas, zero slip (`Sh=Nu=2`), and a declared low-pressure
NH3 *caloric reference*.  Its additive pure-component caloric closure and
ideal-mixture density approximation are not an exact NH3--air mixture EOS.
Withheld: bulk saturation or condensation, wet air, aqueous NH3/fog, spray
interaction, pressure waves, fixed-volume vessels, air entrainment prediction,
rainout/pool evolution, and all gas-only PSS recipient handoff.

The formulation retains the standard Spalding mass logarithm with a nonzero
bulk NH3 mass fraction.  It is informed by the isolated-droplet framework of
[Abramzon & Sirignano (1989)](https://doi.org/10.1016/0017-9310(89)90043-4).
Pure-fluid/interfacial properties use CoolProp; this is not an NH3--air
mixture-EOS validation.  For mixture EOS/VLE work a dedicated mixture model is
required; REFPROP documents mixture property, composition, and fugacity
capabilities separately from pure-fluid state calls.
