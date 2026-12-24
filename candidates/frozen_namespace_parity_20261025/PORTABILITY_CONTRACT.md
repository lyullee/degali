# Frozen parity portability contract

The adapter accepts these optional environment variables.  Without them it
uses the audited Windows paths in `frozen_parity_manifest.json`.

- `DEGALI_FROZEN_PACKAGE`: directory containing frozen `degadisx` Python
  sources, loaded under the test namespace `degali`.
- `DEGALI_PUBLIC_ORACLE_REFERENCE`: immutable `validation/reference.py`
  helper that starts the original native Fortran oracle.  It is an oracle
  helper only, not public solver code.
- `DEGALI_ORIGINAL_TEST`: immutable `test_reference_parity.py` source.
- `DEGALI_NATIVE_ORACLE_ROOT`: immutable root containing `fortran/` and
  `testcases/`.

The Windows defaults are independent literal paths.  In particular, the
native-oracle default is never derived from `DEFAULT_ORIGINAL_TEST.parents`,
so a Linux process with explicit overrides does not attempt to interpret a
Windows path before reading its environment.

`run_group.py` refuses to collect or execute when any of these differs from
the manifest's original-test digest, frozen package tree or per-`.py` digests,
native Fortran input digest, or native testcase-corpus digest.

Tree entries are ordered by the lower-cased tuple of their relative path
components before hashing.  This fixes the same bytes to the same digest on
Windows and a case-sensitive Linux filesystem; it is not a source rewrite.

The native Fortran input digest covers `fortran/` while excluding mutable
`fortran/bin/` and `fortran/obj/`; the corpus digest covers `testcases/`.
For a case-sensitive NuRION build, the runner must record separately:

1. the immutable source-copy digest before aliases;
2. an `INCLUDE_CASE_ALIASES.json` mapping for scratch-only aliases;
3. the post-alias/pre-build digest; and
4. executable/build-product hashes after compilation.

Aliases and build products are not treated as original source, and this
candidate neither creates them nor submits a scheduler job.  The original
test declarations are executed unchanged; only their package/oracle paths
are configured here.
