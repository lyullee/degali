# Vapor NH3 causal receptor candidate

This candidate accepts only a declared **gas-only NH3 + dry air + water**
source state in the legacy ambient-mixture enthalpy reference
`legacy_ambient_mixture_J_per_kg` and density reference
`legacy_contaminant_gas_source_state`.  The source-table `fracv` column is
the legacy liquid mass fraction and must remain zero over the requested
prefix.  Airborne liquid NH3, captured liquid NH3, unknown enthalpy reference,
and unknown density reference fail closed.  Liquid NH3 is never substituted
with water and no evaporation/flash/aerosol calculation is implied.

## Retained physical path

`CausalNativeSource` retains the native source blanket's gravity slumping,
front entrainment, ground heat/water exchange, and gas-mixture thermodynamic
inversion.  Each completed source interval carries its NH3 mass, mixture mass
and **integrated** energy.  The packet PSS input uses `E_interval/M_interval`,
not its endpoint enthalpy: this closes the interval source-to-packet energy
ledger and reports the endpoint-versus-interval difference explicitly.

The propagation step reuses the existing local native PSS dense-phase state:
mass flux, lateral gravity spreading, entrainment, heat addition and the
native PSS composition table.  Its clock is the local profile characteristic
`dt/dx = L/q`, where `L` is the PSS NH3 line inventory and `q` is that sealed
interval's NH3 flux.  This gives `L U dt = m_packet` without a concentration
rescale.  No global event `ALEPH`, `RMAX`, or future source query is used.

## Excluded claims and physics

This is not a global transient DEG2/DEG3/DEG4 replacement.  It does not solve
packet interaction, a full 2-D/3-D dense cloud, a global source/receptor
profile, plume meander, a detector transfer function, or a time-average
observation operator.  Native PSS is only evaluated locally per sealed
packet, so the result must not be labelled validated dense-gas concentration,
sensor response, or aerosol-chain output.

No Gaussian or ballistic kernel is introduced.  A finite interval support is
only a flux-conserving numerical representation of a sealed source interval;
it has no independent experimental qualification.  The report therefore
preserves `WITHHELD_NO_PACKET_AT_RECEPTOR` instead of treating an unsupported
time as physical zero.

## Independent benchmark configuration

Before any accuracy score, an external benchmark must supply: (1) an explicit
gas-only NH3 source-plane history with phase ledger and enthalpy reference;
(2) wind, roughness/stability and source/receptor coordinates on one clock;
(3) time-resolved receptor concentration with documented sensor response and
averaging operator; and (4) uncertainty/permission metadata.  Run the model
only to each observation clock, record its sealed-prefix audit and apply the
same published averaging operator afterward.  The local inventory explicitly
states that no such receptor C(t) data are currently qualified.
