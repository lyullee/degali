# Actual-source finite-carrier endpoint at a common 600 s calendar

The earlier v3 packet audit was a handoff-clock accounting check. It is not a
600 s state for every source bin. This candidate instead evaluates each cohort
at `age = 600 s - generation-bin midpoint` exactly once.

For the 32 rows whose old extinction handoff lay beyond 600 s, all source bins
are bin 2399 of the four actual source histories. Each spans `[599.75, 600.0]`
s, so the requested finite-carrier age is `0.125 s`; no cohort is restarted at
the leak origin. These are 16 physical settings (four source histories, two
carrier ratios, two diameters), each evaluated with the two pre-existing tail
threshold numerical controls. They are not 32 independent physical cases.

The local frozen audit contains 16 physical settings, two tail-threshold
numerical controls per setting (32 endpoint rows), and two bounded-DOP time
refinement controls per endpoint row (64 numerical runs). All runs stop at the common 600 s state
with residual liquid retained. There is no accepted-history interpolation,
forced all-gas replacement, or zero-gas substitution. The recorded maxima are
NH3 phase-mass residual `7.94e-23 kg`, phase-reference enthalpy residual
`1.97e-12 J`, and paired liquid-mass relative refinement difference
`9.58e-13`.

This is a finite-carrier numerical endpoint only. It does not add a position,
momentum, area, receiving thermodynamic reference, plume solver, wet-air
chemistry, condensation, two-phase transport, or experimental validation. It
therefore remains recipient-unqualified.

Audit: `outputs/actual-source-common-calendar-600s-20261025/audit.json`.
