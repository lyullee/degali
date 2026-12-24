# v40 local packet + native PSS experiment

At handoff time `t0`, each finite native source interval creates one immutable
packet: NH3 mass, interval duration, source-time velocity, half-width,
sigma-z, mixture state and enthalpy.  The only position rule is
`x(t)=u(t0)*(t-t0)`; global native `ALEPH` and `RMAX` are not consumed.
The packet's local travelled distance is evaluated by native PSS closure at a
receptor crossing.  No observer profile is regenerated at a later refresh.

The source ledger's `out_NH3` is compared with allocated packet mass, explicit
non-spatial handoff mass, and explicit drain packets.  The residual is an
allocation check, not a proof of full cloud mass conservation after
entrainment/thermal exchange.

The audit also reconstructs an effective packet volume from native source/PSS
line inventory divided by centreline concentration, multiplied by `u*dt`.
Any nonzero `cc × volume − packet_mass` residual is retained as a
mixing-width/support-assumption mismatch; concentration is never rescaled to
hide it.

The finite interval is a rectangular packet support, so lack of intersection
is `WITHHELD_NO_PACKET_AT_RECEPTOR`, not physical zero.  Exact supported zero
is separately labelled.  This is a local-kinematics research candidate only:
its fixed-step PSS integration, finite support representation and per-packet
table handling are not validated for detector use or promotion.
