"""Collect an unchanged subset of the public parity tests against frozen source.

The public test module also contains non-redistributable field-trial tests;
the frozen package intentionally has no ``validation`` package.  To avoid a
fake validation module or an invented skip, this harness executes only the
original declarations up to the field-trial section.  Every retained test and
fixture AST is executed verbatim from the original file.  Group selection is
performed by ``run_group.py``; no assertion value, tolerance, fixture
parameter, or expected native output is changed here.
"""

from __future__ import annotations

import ast
import os
from pathlib import Path

from frozen_namespace import install_frozen_as_degali, install_native_oracle_reference


DEFAULT_ORIGINAL_TEST = Path(
    r"C:\Users\lyul\Desktop\CodexProjects\DEGALI_LH2_확산모델"
    r"\repository\tests\test_reference_parity.py"
)
# Do not derive this from ``DEFAULT_ORIGINAL_TEST.parents``.  On Linux a
# Windows absolute path is a one-component relative PosixPath, so accessing
# ``parents[1]`` raises before the explicit NuRION environment override can
# take effect.  Keep both audited defaults independent, then resolve an
# override before any filesystem access.
DEFAULT_NATIVE_ORACLE_ROOT = Path(
    r"C:\Users\lyul\Desktop\CodexProjects\DEGALI_LH2_확산모델"
    r"\repository\reference"
)


def configured_path(variable: str, default: Path) -> Path:
    value = os.environ.get(variable)
    return Path(value).expanduser() if value else default


ORIGINAL_TEST = configured_path("DEGALI_ORIGINAL_TEST", DEFAULT_ORIGINAL_TEST)
NATIVE_ORACLE_ROOT = configured_path("DEGALI_NATIVE_ORACLE_ROOT", DEFAULT_NATIVE_ORACLE_ROOT)
# The next original top-level section imports degali.validation.rediphem,
# which frozen DEGADISx intentionally does not ship.  It is not part of any
# group in frozen_parity_manifest.json.
FIELD_TRIAL_SECTION_LINE = 2420

install_frozen_as_degali()
install_native_oracle_reference()
tree = ast.parse(ORIGINAL_TEST.read_text(encoding="utf-8"), filename=str(ORIGINAL_TEST))
kept = [node for node in tree.body if getattr(node, "lineno", 0) < FIELD_TRIAL_SECTION_LINE]
module = ast.Module(body=kept, type_ignores=[])
ast.fix_missing_locations(module)

# Preserve the original test's repository-relative oracle path while it is
# executed, then restore this adapter's path for pytest import bookkeeping.
_adapter_file = __file__
globals()["__file__"] = str(ORIGINAL_TEST)
exec(compile(module, str(ORIGINAL_TEST), "exec"), globals())
# This only redirects the original fixture's immutable Fortran oracle root.
# No test body, expected value, tolerance, or fixture parameter is altered.
REFERENCE_ROOT = NATIVE_ORACLE_ROOT
globals()["__file__"] = _adapter_file
