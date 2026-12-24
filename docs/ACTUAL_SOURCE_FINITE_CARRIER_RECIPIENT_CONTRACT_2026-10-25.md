# Actual source-bin → finite-carrier cohort → recipient packet contract

This is an accounting and clock contract, not a qualified recipient handoff or
an experimental validation result. Its implementation is
`candidates/nh3_finite_carrier_cohort_20261025/actual_source_cohort_recipient_contract.py`.
The preserved v1 implementation is limited to mass/clock/capability routing.
The separately frozen v2 implementation
`actual_source_cohort_recipient_contract_v2.py` adds the energy conditions
below; passing its tests is still not recipient qualification.

## Required ledgers

Each actual source bin carries an immutable source identifier, bin index,
generation start/end time, total NH3 mass, stagnation energy, primary-vapour
mass/enthalpy, entrained-liquid mass/enthalpy, captured-liquid
mass/enthalpy, and retained kinetic energy. The flash identity is checked:

`total NH3 = primary vapour + entrained liquid + captured liquid`.

In v2, the independent source-energy identity is also mandatory:

`stagnation energy = primary-vapour reference enthalpy + entrained-liquid reference enthalpy + captured-liquid reference enthalpy + retained kinetic energy`.

The source primary and entrained component ledgers must then match the cohort
initial state at its declared reference states and multiplicity. The separately
allocated dry-air reference enthalpy is added once to form the cohort initial
reference enthalpy. At the endpoint, gas-phase plus residual-liquid **phase
reference enthalpy** must close back to it. It is deliberately not called a
“sensible enthalpy” total.

The finite cohort is allowed only with explicit per-unit carrier-air and
primary-vapour allocation IDs. It reports cohort multiplicity, gas NH3,
residual liquid NH3, dry-air mass, generated vapour, source-captured liquid
outside the cohort, sensible enthalpy, and a separately declared integrated
latent-energy ledger. The current finite-carrier candidate does **not** supply
that integrated latent ledger; absence produces
`WITHHELD_MISSING_EXPLICIT_LATENT_ENERGY_LEDGER`, rather than an invented
zero value.

In v2, a latent-transfer quantity is an optional internal interface diagnostic
only. It is never re-added to the source or recipient phase-reference energy
sum, preventing latent-energy double counting. Retained source kinetic energy
is likewise preserved as `pending resolution`; this contract does not convert
it into recipient thermal or momentum energy.

Residual liquid is never changed into gas for a gas-only recipient. A recipient
must explicitly declare support for gas NH3, residual liquid NH3, dry air,
sensible and latent ledgers, and an absolute clock. The resulting status is
only `UNQUALIFIED_RECIPIENT_PACKET_READY_FOR_CAPABILITY_NEGOTIATION`; no
recipient solver is called.

## Clock rule

The source generation midpoint is `0.5*(bin_start + bin_end)`. The finite
carrier clock starts at that midpoint. Its handoff time is

`source_generation_midpoint + finite_carrier_elapsed_time`.

The requested evaluation time must equal that handoff time because no
post-cohort gas evolution is modelled. A different time, including 600 s,
returns `WITHHELD_POST_COHORT_EVOLUTION_UNMODELED`. Consequently earlier
equal-age 0.01/0.1 s numerical diagnostics are not described as a 600 s
result.

The v2 test suite includes independent actual-ledger-shaped perturbations:
changing only source stagnation energy is rejected, and changing source
entrained-liquid enthalpy while keeping the source energy identity balanced is
also rejected at the source→cohort initial-energy check.

The preserved v1 counterexample is
`C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\results\ress_revision_20261024\recipient_contract_v1_energy_counterexample_root_20261025\audit.json`
(reviewed source SHA-256 `e72700cb…`). It shows that v1 emitted the same
capability-only ready status and phase enthalpy after `+1 J` and `+1e6 J`
stagnation-energy perturbations. The v2 parameterised regression test repeats
both perturbations and rejects them. This is a synthetic contract
counterexample, not experimental evidence.

## v3 clock-guard revision record

The preserved v2 contract did not reject a non-finite or negative
`final.time_s` before its absolute-time comparison. The independently stored
clock counterexample is
`recipient_contract_v2_independent_controls_root_20261025/audit.json`
(reviewed SHA-256 prefix `ce3bfc`). v3 is a separate file, not a replacement
of v2: `actual_source_cohort_recipient_contract_v3.py`, SHA-256
`5a9ba09764d9554e507e41880ccb9c32c6b8dd92895ad959c22410526223d539`.

It rejects non-finite or negative cohort elapsed time, invalid source start/end
times, non-integer or negative bin IDs, non-finite handoff/evaluation times,
and non-finite latent diagnostics. A supplied finite latent diagnostic remains
outside the source and recipient energy sums. The v3 tests reproduce the
`NaN` and `-1 s` elapsed-clock cases and reject both. This is a contract
revision record only; it neither executes a recipient model nor changes the
actual-bin v2 accounting audit.

## Actual-source v3 matrix and recipient-integration invariants

The independently generated actual-source v3 matrix is preserved at
`C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\results\ress_revision_20261024\actual_source_contract_v3_matrix144_root_20261025\audit.json`.
It replays 144 numerical controls across the four source files and three
selected source bins, with every cohort evaluated at its own generation-midpoint
plus extinction clock. It reports zero retained rejections, maximum source
energy residual `1.46e-11 J`, and maximum cohort initial-to-final
phase-reference enthalpy residual `1.43e-6 J`. Some handoff clocks fall after
600 s; the `evaluation_within600s` field is an individual timestamp flag, not
a statement that the cohort is a completed 600 s result.

Any future recipient implementation must accept the packet's phase-reference
enthalpy ledger once, accept the explicit dry-air mass once, and begin its own
clock at `evaluation_time_s`. It must not add finite-carrier elapsed time a
second time, re-add the internal latent diagnostic, discard residual liquid,
or reinterpret retained kinetic energy as thermal energy without a separately
validated conversion. The 144 records are unqualified accounting packets, not
recipient execution, independent experiments, predicted entrainment, or field
validation.

## Numerical-control reclassification record

The first extinction collectors used an absolute `t_ext/d0²` spread threshold
of `1e-3 s m^-2`. The observed scale is approximately `1e8 s m^-2`, so this
criterion falsely labelled floating-point-scale differences as failures. The
original recovery artifacts remain intact:

- `outputs/nurion-actual-primary-finite-carrier-extinction-20261025/snapshot_a03/audit.json`
- `outputs/nurion-actual-primary-finite-carrier-bounded-integrator-20261025/snapshot_a02/audit.json`

The collectors now use an explicitly declared relative threshold of `1e-7`.
The reclassified audits are `snapshot_a04` and `snapshot_a03`, respectively;
both show zero diameter-similarity failures. This changes only the audit
criterion, not any remote calculation, source data, or candidate result.

The v1 Radau/log-coordinate comparison remains a numerical failure record:
its 24 actual-source cases entered a raw `math domain error`. The v2 bounded
Radau control records and withholds its local trial-coordinate rollback limit.
The separately frozen ULP-endpoint candidate tests the identified one-ULP
exact-saturation classification issue without temperature nudge or clipping.
