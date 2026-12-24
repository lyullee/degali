# v38 prefix-horizon native transient contract

## Purpose

Exercise an unmodified native DEGADIS transient source/observer/PSS/SSG path
without letting source rows later than the current analysis clock alter the
result.  The adapter makes an in-memory copied `SourceTable` whose physical
end is `t_h`; no file under `repository/src` is written or patched.

## State at a refresh `t_h`

Input state is the primary-source table over `[0, t_h]`, the immutable deck
parameters, and the native numerical parameter files.  The output is the
native transient forecast generated from that finite release, plus the native
handoff (`ALEPH`, `RMAX`).
The original source algorithm still derives those two scalars from extrema
over the known prefix; it cannot see or use rows for `t > t_h`.

## Guarantees and non-guarantees tested by `run_prefix_regression.py`

Two source records are identical through 5 s and deliberately differ after
5 s.  Each is independently truncated at 5 s then sent through native
`run_transient`.  The test requires exactly identical handoff and run summary.
It records wall time, observer failures and immutable-native SHA-256 values.
The test also reruns a fixed native DEG3 receptor accessor at 30 m as the
available prefix advances from 30 to 60 s.  Any change in timestamps already
at or before 30 s is retained as a causal-consistency failure/limitation;
it is not relabelled as a validation result.

At a knot-less cutoff the default endpoint policy is explicitly `left_hold`:
the last source sample at or before the analysis clock is used.  A caller can
instead provide a measured endpoint state.  No code may interpolate against a
right-hand source row that is not yet available.  The forced native zero-rate
terminal rows report their omitted left-hold continuation mass over the 1.5-s
structural padding; this is a cutoff accounting quantity, not an asserted
physical mass loss.

## Explicit exclusions

This is not a local-kinematics replacement for `ALEPH/RMAX`, a 3-D/obstacle
solver, a validated NH3 dispersion model, or a production promotion.  It is
the smallest executable native-transport causal boundary needed to separate
future-source leakage from the older global-history observer formulation.
