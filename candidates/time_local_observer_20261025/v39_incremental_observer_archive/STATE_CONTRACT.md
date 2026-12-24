# v39 append-only observer archive

At each refresh, native v38 runs with a finite source prefix and its own
native `ALEPH/RMAX`.  Every selected `ObserverResult` is copied into an
append-only archive with that handoff.  Profiles present at an earlier refresh
are never regenerated or replaced.  A detector query at `t <= h1` is served
by the h1 checkpoint; its old observer rows are not re-integrated at h2.

The native consumers frozen per batch are the observer-frame `ALEPH/RMAX`
(`core/observer.py:78-149`), profile timestamp mapping
(`core/transient.py:277`), and source handoff calculation
(`core/driver.py:511-530`).  This freezes **batch-level** kinematics, not a
new local observer equation.

Outside a native snapshot's support, the result is `WITHHELD`, never zero.
`PHYSICAL_ZERO_NATIVE_SUPPORTED` is reserved only for an exact zero within
an assembled native support.  Fixed-detector mass concentration is available;
volume-percent conversion is withheld because each observer owns a different
mixing table.

Mass/transport limitation: forced zero-rate prefix termination occurs in each
v38 batch.  The archive retains its cutoff-rate/padding accounting but makes
no claim of global mass closure when batch profiles are combined.  This is an
anti-recomputation experiment, not detector validation or production release.
