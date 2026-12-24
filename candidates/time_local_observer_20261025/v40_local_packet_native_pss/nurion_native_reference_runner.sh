#!/usr/bin/env bash
# Portable, scratch-isolated native DEGADIS EPA fixture runner.
# Does NOT submit PBS jobs.  Run from a Linux checkout of this repository.
set -euo pipefail

MODE="${1:---probe}"                 # --probe, --run, or --pytest
SOURCE_REPO="${DEGALI_SOURCE_REPO:-$PWD}"
RUN_TAG="${NURION_RUN_TAG:-degali_native_reference_$(date +%Y%m%d_%H%M%S)}"
SCRATCH_BASE="${NURION_SCRATCH_BASE:-/scratch/${USER}}"
DEST="${SCRATCH_BASE}/${RUN_TAG}"
PYTHON_BIN="${NURION_PYTHON:-python3}"

die(){ echo "ERROR: $*" >&2; exit 2; }
[[ -d "$SOURCE_REPO/reference/fortran" ]] || die "DEGALI_SOURCE_REPO must be a repository root"
[[ "$MODE" == "--probe" || "$MODE" == "--run" || "$MODE" == "--pytest" ]] || die "mode: --probe|--run|--pytest"

echo "host=$(hostname) mode=$MODE source=$SOURCE_REPO"
echo "scratch_target=$DEST"
command -v gfortran >/dev/null && gfortran --version | head -1 || true
command -v qsub >/dev/null && qsub --version 2>&1 | head -1 || true
"$PYTHON_BIN" --version || true

if [[ "$MODE" == "--probe" ]]; then
  echo "PROBE_ONLY: no source copied, compiled, or submitted."
  exit 0
fi

# Build policy: an allocated PBS node is acceptable.  A login-node build must
# be expressly opted in after the site policy has been checked.
if [[ -z "${PBS_JOBID:-}" && "${NURION_ALLOW_LOGIN_COMPILE:-0}" != "1" ]]; then
  die "Refusing login-node compilation. Submit nurion_native_reference_pbs.sh, or set NURION_ALLOW_LOGIN_COMPILE=1 only if site policy permits."
fi
[[ ! -e "$DEST" ]] || die "refusing to overwrite existing scratch target: $DEST"
mkdir -p "$DEST"

# Copy only redistributable oracle sources, EPA fixtures, the Python port and
# its reference parity test.  REDIPHEM / external field datasets are excluded.
tar -C "$SOURCE_REPO" -cf - \
  reference/fortran reference/testcases src/degali tests/test_reference_parity.py \
  pyproject.toml LICENSE | tar -C "$DEST" -xf -
find "$DEST" -type f -print0 | sort -z | xargs -0 sha256sum > "$DEST/SHA256SUMS.source-copy"

# The supplied DEGADIS sources retain historical INCLUDE spellings such as
# 'DEG1.prm', while the portable tree contains lower-case filenames.  Linux
# is case-sensitive.  Do not change a source line: create a byte-identical
# scratch-only alias for each requested spelling and record every alias.
"$PYTHON_BIN" - "$DEST/reference/fortran" "$DEST/INCLUDE_CASE_ALIASES.json" <<'PY'
import hashlib, json, re, shutil, sys
from pathlib import Path
root = Path(sys.argv[1])
out = Path(sys.argv[2])
requested = set()
pattern = re.compile(r"^\s*INCLUDE\s*['\"]([^'\"]+)['\"]", re.I)
for source in root.glob('*.for'):
    for line in source.read_text(errors='replace').splitlines():
        m = pattern.match(line)
        if m:
            requested.add(m.group(1))
records = []
for name in sorted(requested):
    target = root / name
    if target.exists():
        continue
    matches = sorted((p for p in root.iterdir() if p.name.casefold() == name.casefold()), key=lambda p: p.name)
    digests = {hashlib.sha256(p.read_bytes()).hexdigest() for p in matches}
    if not matches or len(digests) != 1:
        raise RuntimeError(f'cannot make unambiguous case alias for {name!r}: matches={matches!r}')
    source = matches[0]
    shutil.copyfile(source, target)
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    if digest != hashlib.sha256(source.read_bytes()).hexdigest():
        raise RuntimeError(f'non-identical alias for {name!r}')
    records.append({'requested': name, 'copied_from': source.name, 'sha256': digest})
out.write_text(json.dumps({'schema': 'degali.include-case-alias.v1', 'aliases': records}, indent=2) + '\n')
print(f'INCLUDE_CASE_ALIASES={len(records)}')
PY
find "$DEST" -type f -print0 | sort -z | xargs -0 sha256sum > "$DEST/SHA256SUMS.before"

cd "$DEST/reference/fortran"
bash build.sh 2>&1 | tee "$DEST/build.log"
[[ -x bin/deg1 && -x bin/deg2s && -x bin/deg2 && -x bin/deg3 && -x bin/probe ]] || die "native build incomplete"

run_case(){
  local case="$1"; shift
  local work="$DEST/work/$case"
  mkdir -p "$work"
  # Mirror Reference.run exactly: case-specific files are lower-cased and
  # CRLF-normalised; shared EXAMPLE error tables are re-named per case.
  "$PYTHON_BIN" - "$DEST/reference/testcases" "$work" "$case" <<'PY'
import sys
from pathlib import Path
src = Path(sys.argv[1])
work = Path(sys.argv[2])
case = sys.argv[3]
for p in src.iterdir():
    if p.is_file() and p.stem.lower() == case.lower():
        (work / p.name.lower()).write_bytes(p.read_bytes().replace(b'\r\n', b'\n'))
for ext in ('er1', 'er2', 'er3'):
    p = src / f'EXAMPLE.{ext.upper()}'
    if p.exists():
        (work / f'{case.lower()}.{ext}').write_bytes(p.read_bytes().replace(b'\r\n', b'\n'))
PY
  [[ -e "$work/${case}.lis" ]] && mv "$work/${case}.lis" "$work/${case}.ref.lis"
  for exe in "$@"; do
    (cd "$work" && "$DEST/reference/fortran/bin/$exe" "$case" >"${exe}.stdout" 2>"${exe}.stderr")
  done
  if [[ -f "$work/${case}.inp" ]]; then
    (cd "$work" && "$DEST/reference/fortran/bin/probe" "$case" >probe.stdout 2>probe.stderr) || true
  fi
}

run_case b9 deg1 deg2s
run_case b9t deg1 deg2 deg3

# EPA listings contain timestamps.  Preserve both raw outputs and make only a
# timestamp-insensitive diagnostic comparison; this is not a substitute for
# pytest's full precision probe assertions.
"$PYTHON_BIN" - "$DEST" <<'PY'
import re, sys
from pathlib import Path
root=Path(sys.argv[1]); stamp=re.compile(r'\d{1,2}-[A-Z]{3}-\d{4}')
out={}
for case in ('b9','b9t'):
    work=root/'work'/case; ref=work/f'{case}.ref.lis'
    produced=''.join((work/f'{case}.{ext}').read_text(errors='replace') for ext in ('out','scl','sr3') if (work/f'{case}.{ext}').exists())
    if not ref.exists() or not produced:
        out[case]={'status':'WITHHELD_MISSING_LISTING','reference':ref.exists(),'produced':bool(produced)}; continue
    a=[x.rstrip() for x in ref.read_text(errors='replace').replace('\r','').replace('\x1a','').splitlines()]
    b=[x.rstrip() for x in produced.replace('\r','').replace('\x1a','').splitlines()]
    bad=[(x,y) for x,y in zip(a,b) if x!=y and not(stamp.search(x) or stamp.search(y))]
    out[case]={'status':'PASS' if not bad else 'DIAGNOSTIC_DIFFERENCE','mismatch_count':len(bad),'first_mismatch':bad[:1]}
(root/'listing_diagnostic.json').write_text(__import__('json').dumps(out,indent=2))
print(out)
PY

if [[ "$MODE" == "--pytest" ]]; then
  export PYTHONPATH="$DEST/src${PYTHONPATH:+:$PYTHONPATH}"
  "$PYTHON_BIN" -m pytest "$DEST/tests/test_reference_parity.py" -k 'test_fortran_reproduces_epa_golden or test_observer_release_window' -q 2>&1 | tee "$DEST/pytest.log"
fi

find "$DEST" -type f -print0 | sort -z | xargs -0 sha256sum > "$DEST/SHA256SUMS.after"
echo "COMPLETE scratch=$DEST"
