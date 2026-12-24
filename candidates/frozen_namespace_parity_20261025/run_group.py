"""Hash-gated collector/runner for the frozen namespace parity candidate.

Default mode is collection only.  ``--execute`` is explicit and never submits
remote work.  A changed frozen package, public test source, or native oracle
stops the command before pytest runs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "frozen_parity_manifest.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha256_tree(
    path: Path,
    *,
    ignore_bytecode: bool = False,
    exclude_top_level: set[str] | None = None,
) -> str:
    digest = hashlib.sha256()
    files = [
        item for item in path.rglob("*")
        if item.is_file()
        and (not ignore_bytecode or "__pycache__" not in item.parts)
        and (not exclude_top_level or item.relative_to(path).parts[0] not in exclude_top_level)
    ]
    # The manifest was produced on Windows.  Sorting Path objects directly
    # makes `ABC.for`/`abc.for` ordering host-dependent, despite unchanged
    # bytes.  Sort the relative path components case-insensitively so the
    # immutable-input digest is portable between Windows and case-sensitive
    # Linux/NuRION filesystems.
    files.sort(key=lambda item: tuple(part.lower() for part in item.relative_to(path).parts))
    for item in files:
        relative = item.relative_to(path).as_posix().encode()
        digest.update(relative + b"\0" + sha256_file(item).encode() + b"\n")
    return digest.hexdigest()


def configured_path(variable: str, default: str) -> Path:
    return Path(os.environ.get(variable, default)).expanduser()


def verify(manifest: dict) -> None:
    evidence = manifest["evidence"]
    original_test = configured_path("DEGALI_ORIGINAL_TEST", evidence["original_test_path"])
    frozen_package = configured_path("DEGALI_FROZEN_PACKAGE", evidence["frozen_package_path"])
    native_oracle = configured_path("DEGALI_NATIVE_ORACLE_ROOT", evidence["native_oracle_root_path"])
    public_oracle_reference = configured_path(
        "DEGALI_PUBLIC_ORACLE_REFERENCE", evidence["public_oracle_reference_path"]
    )
    checks = {
        "original_test": sha256_file(original_test),
        # The frozen package digest intentionally excludes runtime bytecode.
        "frozen_package_tree": sha256_tree(frozen_package, ignore_bytecode=True),
        "public_oracle_reference": sha256_file(public_oracle_reference),
        "native_fortran_inputs": sha256_tree(
            native_oracle / "fortran", exclude_top_level={"bin", "obj"}
        ),
        "native_testcase_corpus": sha256_tree(native_oracle / "testcases"),
    }
    for name, got in checks.items():
        want = evidence[f"{name}_sha256"]
        if got != want:
            raise RuntimeError(f"hash mismatch for {name}: expected {want}, got {got}")
    for relative, want in evidence["frozen_python_files_sha256"].items():
        got = sha256_file(frozen_package / relative)
        if got != want:
            raise RuntimeError(
                f"hash mismatch for frozen package file {relative}: expected {want}, got {got}"
            )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=("direct_component", "legacy_route", "jet", "api_inapplicable"), required=True)
    parser.add_argument("--execute", action="store_true", help="run selected tests; default is --collect-only")
    args, rest = parser.parse_known_args()
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    verify(manifest)
    group = manifest["groups"][args.group]
    if group["classification"] == "API_INAPPLICABLE":
        raise SystemExit(group["reason"])
    names = group["tests"]
    expression = " or ".join(names)
    command = [sys.executable, "-m", "pytest", str(HERE / "test_frozen_namespace_parity.py"), "-k", expression, "-p", "no:cacheprovider"]
    if not args.execute:
        command.append("--collect-only")
    command.extend(rest)
    print(" ".join(command), flush=True)
    return subprocess.run(command, cwd=HERE, check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())
