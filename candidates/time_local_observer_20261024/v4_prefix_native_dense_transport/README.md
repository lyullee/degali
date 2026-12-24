# Native heavy-gas causal-prefix probe

`prefix_native_dense_transport.py` is a controlled synthetic test that calls the unmodified `degadisx` source, observer, dense-phase (`PSS`) and Gaussian-phase (`SSG`) paths.  A report at time `t` is made by rebuilding the input only from source knots at or before `t`; therefore a later source change is unavailable to the calculation.

It is deliberately not presented as a production transient solver.  It recomputes the native model for each report time and does not provide persistent parcel momentum exchange, a validated NH3-water phase closure, or validation against warm098 receptors.  The warm098 contract is hashed only for provenance.

Run with the NH3 project's Python environment and its vendor/source paths exposed:

```powershell
$env:PYTHONPATH = 'C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\vendor\degadisx_pkg;C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\src'
& 'C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\.venv\Scripts\python.exe' .\prefix_native_dense_transport.py
```

`result_strict.json` is intentionally excluded from creation by the script when it already exists, preserving one recorded execution.  The earlier `result.json` is retained as a non-qualified raw-extent diagnostic. Unsupported receptor/time samples remain explicitly unsupported rather than being zero-filled.  More strictly, if any native observer fails in a run, all receptor samples from that run are marked `WITHHELD_NATIVE_OBSERVER_FAILURE`; geometric field extent alone is not treated as evidence that an interpolated receptor value is valid.
