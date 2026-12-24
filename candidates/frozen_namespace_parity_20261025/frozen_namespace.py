"""Load the frozen DEGADISx package under the public test namespace.

This adapter is deliberately namespace-only: it executes files from the
immutable frozen package as ``degali`` and does not copy, patch, or modify
them.  It exists so the original parity assertions can be collected without
changing their values, tolerances, or fixtures.
"""

from __future__ import annotations

import importlib.util
import os
import sys
import types
from pathlib import Path


DEFAULT_FROZEN_PACKAGE = Path(
    r"C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가\results"
    r"\ress_revision_20261023\causal_native_source_candidate"
    r"\degadisx_pkg\degadisx"
)
DEFAULT_PUBLIC_ORACLE_REFERENCE = Path(
    r"C:\Users\lyul\Desktop\CodexProjects\DEGALI_LH2_확산모델"
    r"\repository\src\degali\validation\reference.py"
)


def configured_path(variable: str, default: Path) -> Path:
    """Return an explicit portability override or the audited Windows default."""
    value = os.environ.get(variable)
    return Path(value).expanduser() if value else default


def frozen_package_path() -> Path:
    return configured_path("DEGALI_FROZEN_PACKAGE", DEFAULT_FROZEN_PACKAGE)


def public_oracle_reference_path() -> Path:
    return configured_path("DEGALI_PUBLIC_ORACLE_REFERENCE", DEFAULT_PUBLIC_ORACLE_REFERENCE)


def install_frozen_as_degali() -> None:
    """Install frozen ``degadisx`` source at the ``degali`` module name.

    An existing unrelated ``degali`` import is an error, rather than a silent
    fall-back to public source.  Relative imports then remain inside the
    frozen directory because its package search location is the only path.
    """
    frozen = frozen_package_path().resolve()
    existing = sys.modules.get("degali")
    if existing is not None:
        origin = Path(getattr(existing, "__file__", "")).resolve()
        if origin.parent == frozen:
            return
        raise RuntimeError(
            "refusing mixed public/frozen parity import: "
            f"degali is already loaded from {origin}"
        )
    if not (frozen / "__init__.py").is_file():
        raise FileNotFoundError(f"frozen package not found: {frozen}")

    spec = importlib.util.spec_from_file_location(
        "degali",
        frozen / "__init__.py",
        submodule_search_locations=[str(frozen)],
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("could not construct frozen degali import spec")
    module = importlib.util.module_from_spec(spec)
    sys.modules["degali"] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop("degali", None)
        raise


def install_native_oracle_reference() -> None:
    """Expose only the immutable public native-oracle runner as a helper.

    ``Reference`` starts the original Fortran executables; it is not a DEGALI
    solver module.  Frozen DEGADISx deliberately does not distribute the
    public validation package, so this explicit alias is preferable to a
    fake fixture, a fake skip, or silently importing public model code.
    """
    source = public_oracle_reference_path().resolve()
    if "degali.validation.reference" in sys.modules:
        return
    validation = types.ModuleType("degali.validation")
    validation.__path__ = [str(source.parent)]
    sys.modules["degali.validation"] = validation
    spec = importlib.util.spec_from_file_location(
        "degali.validation.reference", source
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("could not construct native-oracle reference import spec")
    module = importlib.util.module_from_spec(spec)
    sys.modules["degali.validation.reference"] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop("degali.validation.reference", None)
        sys.modules.pop("degali.validation", None)
        raise
