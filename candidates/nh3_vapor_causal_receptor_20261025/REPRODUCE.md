# Reproduction and NuRION array contract

Run the local fail-closed checks from the candidate directory:

```powershell
$env:DEGALI_REPOSITORY_ROOT = 'C:\\path\\to\\repository'
$env:RESS_STUDY_ROOT = 'C:\\path\\to\\study-root'
python -m pytest -q test_nh3_vapor_causal_receptor.py
python run_audit.py --until-s 10 --distance-m 10 --declared-vapour-nh3-kg 1 `
  --output artifacts/vapor_nh3_prefix_distance_10m.json
```

The audit must retain `aerosol_chain_completed=false`,
`dense_gas_field_validated=false`, and `detector_qualified=false`; a result
with any of those claims changed requires independent evidence, not a code
setting.

For independent 10, 30, 100 and 300 m prefix checks, copy the repository,
study inputs and this candidate to the worker-visible filesystem.  Set the
following absolute worker paths before submitting `nurion_vapor_nh3_causal_receptor.pbs`:

```bash
export DEGALI_REPOSITORY_ROOT=/work/.../repository
export RESS_STUDY_ROOT=/work/.../study-root
export RESS_CANDIDATE_ROOT=/work/.../nh3_vapor_causal_receptor_20261025
export RESS_OUTPUT_ROOT=/work/.../new-results
export RESS_PYTHON=/work/.../python
qsub nurion_vapor_nh3_causal_receptor.pbs
```

The PBS file is a four-member array with separate output files.  It is a
reproduction command only; no NuRION submission is made by this candidate.

## Parallel software-contract matrix

`matrix_spec.json` is an immutable fixture for five independent checks:
temporal refinement, local-PSS spatial refinement, a local distance slice,
thermodynamic inversion plus phase fail-closed behavior, and identical-past /
different-future isolation.  Each emitted JSON includes the fixture hash,
candidate-file hashes and external-input hashes.

```powershell
python run_contract_matrix.py --case all --output artifacts/contract_matrix_local.json
```

For a scheduler-visible candidate snapshot, use
`nurion_vapor_nh3_contract_matrix.pbs` after setting the same five worker
environment variables above, with `RESS_CANDIDATE_ROOT` pointed to this
directory.  It is a five-member PBS array and writes one independent JSON per
case:

```bash
qsub nurion_vapor_nh3_contract_matrix.pbs
```

`SOFTWARE_CONTRACT_MATRIX_PASSED_NOT_RECEPTOR_FIELD_VALIDATED` means only that
the numerical/phase/source-prefix contract passed.  It cannot be converted to
a concentration, aerosol, detector or experimental-validation claim.

## RH=0 NH3-droplet candidate fixtures

The separate `nh3_droplet_evaporation.py` candidate accepts only prescribed
dry air and an explicit liquid-NH3 property/surface-vapour-pressure set.  It
is designed to consume the existing conservative-flash **entrained-liquid**
ledger through a caller-prescribed diameter; it does not infer flash quality,
capture, breakup, rainout, water uptake or fog.

```powershell
$env:RESS_STUDY_ROOT = 'C:\\path\\to\\study-root'
python -m pytest -q test_nh3_droplet_evaporation.py
python run_droplet_contract.py --case all --output artifacts/droplet_contract_local.json
```

The required native-vapour reference-energy audit is normally resolved at
`$env:RESS_STUDY_ROOT\results\ress_revision_20261024\native_vapor_reference_energy_audit_20261025.json`;
override its worker path with `RESS_NATIVE_VAPOR_ENERGY_AUDIT` if needed.
`nurion_nh3_droplet_contract.pbs` is a six-member independent fixture array
for owner-initiated submission.  Passing status remains
`DROPLET_CONTRACT_PASSED_NOT_SPRAY_OR_FIELD_VALIDATED`.
