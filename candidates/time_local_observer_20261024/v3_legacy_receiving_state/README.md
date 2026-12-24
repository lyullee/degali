# v3 legacy receiving-state candidate

This isolated candidate retains the warm098 legacy thermodynamic datum. It
does **not** convert to a new EOS and does **not** implement dispersion.

Input is independent NH3, dry-air and water masses plus total legacy referenced
heat. `LegacyBackend` and `Thermo` recover temperature and density only when
the stated enthalpy has a root inside a declared temperature bracket. Failure
is retained instead of clamped. The full-record bracket used in the warm098
regression is derived from its stored node temperatures; it must not be reused
as a scenario-independent physical closure.

A zero-rate record has no transported packet inventory. It can still be
regressed as a unit-mixture *stored source-state* basis, but it is never
silently replaced by a tiny positive source rate. Tiny positive rates retain
their temperature/density state and their correspondingly tiny mass ledger.

Run:

```powershell
& ..\..\..\.venv\Scripts\python.exe -m unittest -v test_legacy_receiving_state.py
& ..\..\..\.venv\Scripts\python.exe run_warm098_regression.py --contract "C:\...\warm098_contract.json"
```

The candidate is not an NH3-water absorption, condensation, phase-equilibrium,
jet-momentum, gravity-current or externally validated model.
