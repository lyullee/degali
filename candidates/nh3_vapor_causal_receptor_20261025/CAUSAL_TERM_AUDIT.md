# Causal-term audit: vapor NH3 source to local PSS

## What is deliberately causal

`causal_native_source.py` establishes a prefix-only source contract.  Its
`PrimaryPrefix.tend` property raises, and querying beyond `allowed_time`
raises while incrementing `future_queries` (lines 31--55 in the frozen
candidate).  `VaporNH3CausalReceptor.advance_to(t)` first validates the
phase/thermodynamic source prefix through `t`, then seals only newly completed
intervals.  `sample_now()` evaluates only those sealed intervals.

For a completed interval `i`, the implemented source terms are:

\[
m_i=\Delta t_i\,F_{\rm NH3,i},\qquad
M_i=\Delta t_i\,F_{\rm mix,i},\qquad
E_i=\Delta t_i\,F_{E,i}.
\]

The local-PSS packet receives `m_i`, `M_i`, and `h_i=E_i/M_i`, not the
instantaneous endpoint enthalpy.  The separate endpoint-minus-interval energy
difference is retained in the audit.  This prevents a finite source interval
from silently gaining or losing energy at the handoff.

The inherited local characteristic uses the native PSS line inventory `L_i`
and interval NH3 flux `q_i=m_i/\Delta t_i`:

\[
U_i=q_i/L_i,\qquad \tau_i(x)=\int_0^x L_i(s)/q_i\,ds,
\]

with support `[t_i-\Delta t_i+\tau_i, t_i+\tau_i)`.  Thus `L_i U_i
\Delta t_i=m_i`.  The local implementation explicitly documents no centring
shift or future-source query at
`interval_characteristic_transport.py:173`, and reports both global flags
false.

## Retained source and local-PSS terms

The frozen causal source continues to use the blanket source closures:
primary mixture/NH3 influx, front wet-air entrainment, ground-water exchange,
ground heat, out-mixture and out-enthalpy ledgers.  Its balance residual is
exposed by `snapshot()` (lines 229--243).  Its handoff carries the local
radius, vertical scale, NH3 concentration, water/dry-air fractions, density,
temperature, rate, line inventory and integrated interval mass/energy (lines
208--227).

The local PSS calculation retains its native mass flux, lateral gravity
spreading, entrainment, heat addition, composition-table and profile-line
inventory calculation.  No Gaussian or ballistic concentration kernel is
introduced in this candidate.

## Terms intentionally excluded rather than frozen

The legacy full-event transient driver exports `aleph`, `rmax` and `tend`
(`degadisx/run.py:135`) and derives a global release-time/sorting schedule
with `rmax` and `aleph` (`degadisx/run.py:235--306`).  This candidate does not
call that driver for current-time receptor output, and does not replace those
event-wide quantities with frozen constants.  Its result is therefore a local
mass/energy-conserving PSS packet representation, **not** a full transient
dense-cloud field.

Consequently excluded are packet interaction, 2-D/3-D cloud geometry,
meander, a global source/receptor profile, detector dynamics and an observation
averaging operator.  No conclusion about receptor `C(t)`, a sensor, or an
experiment/CFD accuracy score follows until an independent, phase-resolved
time-series benchmark and the matching observation operator are supplied.
