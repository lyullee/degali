# Time-local parcel/observer candidate

This separate candidate is a synthetic, time-causal parcel model written to
test a replacement architecture for the global `aleph`/`rmax` observer closure.
It does not modify DEGALI or the NH3 source campaign. It is neither a DEGADIS
reproduction nor an NH3 dispersion validation model.

## State and closure

At every release event `t_k`, a parcel carries `m_k = q(t_k) Δt`. Its source
radius is `R_k = R0 + c sqrt(M_emitted(t_k-))`, so it depends only on already
emitted mass. Parcel position is advanced chronologically with `dx/dt = U`.
The concentration at a receptor is the sum of normalized 3-D Gaussian parcel
mass densities. Each parcel mass is retained until domain outflow, producing
the exact ledger `emitted = active + outflow + residual`.

The source radius law and Gaussian diffusivities are deliberately synthetic.
They do not represent NH3 phase change, absorption/heat, momentum, dense-gas
gravity currents, obstacles, or a calibrated atmospheric dispersion law.

## Contract

Input: non-negative piecewise-constant mass rates, release and transport clocks,
and receptor positions. Output: chronological concentration snapshots and a
source–parcel–outflow mass ledger. Saved snapshots are not revisited after time
advances; different future source rates must produce identical common prefix
snapshots.

Run from this directory:

```powershell
& ..\..\.venv\Scripts\python.exe -m unittest -v test_time_local_observer.py
& ..\..\.venv\Scripts\python.exe run_experiments.py
```

`results_v2.json` is intentionally non-overwriting. It contains source hashes,
prefix-causality output, mass ledger, release-interval refinement and an
independent transport-clock refinement. The latter is exact for the present
constant-wind transport equation and is a regression check, not a turbulent
transport convergence proof.
Constant-rate refinement is a numerical comparison against a finer run of this
same surrogate, not an analytical or external physical validation.
