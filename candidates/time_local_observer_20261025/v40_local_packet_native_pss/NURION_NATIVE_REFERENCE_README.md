# Nurion native EPA/Burro oracle runner

## Scope and separation

This runner only compiles and runs the repository's patched original DEGADIS
2.1 Fortran oracle and shipped EPA B9/B9T fixtures.  It is intended to remove
the Windows-only skip on native reference parity.  It does **not** validate
v40's NH3 local-packet physics, does not run REDIPHEM field data, and submits
no jobs itself.

## Read-only source manifest

The runner reads and copies to a fresh scratch folder only:

- `reference/fortran/**` — original oracle plus documented portability patches
- `reference/testcases/**` — shipped EPA B9/B9T fixtures and EPA listings
- `src/degali/**`, `tests/test_reference_parity.py`, `pyproject.toml`, `LICENSE`

It excludes `outputs/`, `candidates/`, untracked user work, REDIPHEM, and any
external study data.  SHA-256 manifests are made before and after execution.
No source path is edited.

The historical Fortran retains case-insensitive `INCLUDE` spellings (for
example `DEG1.prm`) while the portable files may use lower case.  After the
read-only copy, the runner creates only the required, byte-identical filename
aliases inside scratch and records them in `INCLUDE_CASE_ALIASES.json`.
`SHA256SUMS.source-copy` records the pre-alias copy; `SHA256SUMS.before` then
records the exact tree given to `gfortran`.  Neither operation edits the
repository source.

## Requirements

- Linux `bash`, GNU `tar`, `sha256sum`, and `gfortran` supporting legacy fixed
  form options: `-std=legacy -fno-automatic -fd-lines-as-comments`
- Python environment with `pytest`, NumPy and repository dependencies.  The
  supplied path is `/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python`.
- The runner expects an existing Linux copy of this repository identified by
  `DEGALI_SOURCE_REPO`; it does not assume Windows paths are mounted remotely.

## Login policy and PBS execution

First run only a capability probe:

```bash
export DEGALI_SOURCE_REPO=/path/to/DEGALI_TRANSFER_2026-09-21/repository
export NURION_PYTHON=/scratch/r1021a02/ress_ammonia_benchmark_20261024_v1/env/bin/python
bash candidates/time_local_observer_20261025/v40_local_packet_native_pss/nurion_native_reference_runner.sh --probe
```

`--run` and `--pytest` refuse a login-node compilation unless
`NURION_ALLOW_LOGIN_COMPILE=1` is explicitly set.  If policy requires compute
nodes, submit the provided PBS script yourself:

```bash
qsub -v DEGALI_SOURCE_REPO="$DEGALI_SOURCE_REPO",NURION_PYTHON="$NURION_PYTHON" \
  candidates/time_local_observer_20261025/v40_local_packet_native_pss/nurion_native_reference_pbs.sh
```

The run produces a new `/scratch/$USER/degali_native_reference_YYYY...`
folder containing build logs, raw listings, native probes, pytest log, listing
diagnostic and file hashes.

## Data and redistribution boundary

The EPA fixtures already packaged in this repository are copied only to the
user's scratch workspace for execution.  REDIPHEM/Burro field datasets are
marked non-redistributable in the native test suite and are deliberately not
copied or invoked.  Passing B9/B9T native parity establishes only that the
Fortran oracle is runnable; it is not NH3 local-packet validation.
