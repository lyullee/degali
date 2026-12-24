# Finite-carrier entry dispatch: subcooled versus exactly saturated NH3

`finite_carrier_entry_dispatch_v1.py` is a conservative gate between the two
existing finite-carrier reference models. It is not a flash solver, source
partition, geometry handoff, recipient adapter, or validation result.

The exactly saturated route is admitted only when the paired source liquid
temperature equals `Tsat(P)` within the declared tolerance and its liquid
specific enthalpy agrees with the saturated-liquid property value at that same
pressure. It preserves any explicit primary-vapour mass and energy ledger.

The subcooled dry-carrier route is admitted only when `P-Psat(T)` exceeds the
declared near-saturation margin, the paired source liquid enthalpy agrees with
the subcooled `h(T,P)` value, and the source primary-vapour mass and energy are
both zero. The current subcooled candidate has no source-primary energy root;
a nonzero primary ledger is withheld rather than discarded.

For the generic designed source point 6, the paired endpoint examples
`T=239.20009037 K, h=191574.172654 J/kg` and
`T=239.50332017 K, h=192927.635576 J/kg` satisfy the subcooled gate at
101325 Pa (about 3186 Pa and 1673 Pa pressure subcooling). Summary extrema
must not be cross-paired: an unrelated temperature/enthalpy pairing is
withheld, not corrected by heating to saturation.

This covers generic designed-source entry only; it makes no claim for measured
inputs and does not solve wet air, condensation, two-phase transport, legacy
recipient reference conversion, or spatial/momentum handoff.
