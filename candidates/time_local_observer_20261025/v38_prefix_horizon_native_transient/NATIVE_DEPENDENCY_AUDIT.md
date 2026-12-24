# Native ALEPH/RMAX and thinning consumer audit

This audit is descriptive only.  No file under `repository/src` was edited.
Hashes of the four transport files are stored in `prefix_regression_audit.json`.

| Native consumer | Evidence | Consequence |
|---|---:|---|
| Source-wide `RMAX` accumulation | `core/driver.py:142, 437` | Radius extrema persist across the completed source calculation. |
| Final `ALEPH` formation | `core/driver.py:511-530` | One `ALEPH` is calculated after the source run from global source extrema. |
| Observer frame | `core/observer.py:78-149` | Every observer's position, velocity, and source-edge crossings use that one pair. |
| Transient profile timestamps | `core/transient.py:160, 277` | The PSS/SSG distance solution is mapped to time by the same global pair. |
| Snapshot horizon generation | `core/timesort.py:59, 78-79` | Time-sort bounds also use the global pair. |
| Thermodynamic table thinning | `core/thermo.py:957-1050` | This is concentration-table compression, constructed before transport; it is not a source-time/future consumer. |

## v38 intervention boundary

`prefix_native_transport.py` replaces no native formula.  It copies source
rows up to a declared clock and encodes the native-required zero-rate terminal
rows in memory.  The unchanged native source computes `ALEPH/RMAX` only from
that copy, and unchanged observer/PSS/SSG code subsequently forecasts the
emitted cloud.  Consequently v38 removes *later source-table influence* from
a refresh but does **not** cure the native formulation's one-pair-within-prefix
kinematics.
