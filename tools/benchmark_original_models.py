"""Build local original Fortran references and run recorded comparison decks.

Never imports SLABx. DEGADIS uses the existing portability-only Fortran tree;
every source, executable, input and output receives a SHA-256 fingerprint.
FFI horizontal releases are outside original JETPLU's vertical-source route.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")


def csv_out(path, rows):
    if not rows:
        return
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fresh_dir(path):
    for number in range(10000):
        candidate = path if number == 0 else path.with_name(f"{path.name}-run{number}")
        try:
            candidate.mkdir()
            return candidate
        except FileExistsError:
            continue
    raise RuntimeError(f"Too many prior runs: {path}")


def execute(command, cwd, label, timeout=60):
    start = time.perf_counter()
    proc = subprocess.run([str(x) for x in command], cwd=cwd,
                          capture_output=True, text=True, errors="replace", timeout=timeout)
    seconds = time.perf_counter() - start
    (cwd / f"{label}.stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (cwd / f"{label}.stderr.txt").write_text(proc.stderr, encoding="utf-8")
    if proc.returncode:
        raise RuntimeError(f"{label}: rc={proc.returncode}: {proc.stderr[-1800:]}")
    return seconds


def build(out, compiler, slab_source):
    builddir = out / "build"
    builddir.mkdir()
    src = ROOT / "reference" / "fortran"
    manifest = {"compiler": str(compiler), "sources": {}, "binaries": {},
                "degadis_route": "original DEGADIS 2.1 with existing portability shims"}
    manifest["compiler_version"] = subprocess.check_output([str(compiler), "--version"], text=True)
    for path in src.glob("*.for"):
        manifest["sources"][path.name] = sha(path)
    for path in src.glob("*.prm"):
        manifest["sources"][path.name] = sha(path)
    flags = ["-std=legacy", "-fno-automatic", "-fd-lines-as-comments",
             "-ffixed-line-length-132", "-w", "-O1"]
    links = {}
    for line in (src / "build.sh").read_text().splitlines():
        if line.startswith("link ") and not line.startswith("link probe"):
            parts = line.split()
            if parts[1] in ("deg1", "deg2", "deg2s", "deg3", "deg4", "jetplu", "degbridg"):
                links[parts[1]] = parts[2:]
    names = sorted({"MSSHIM"} | {n for values in links.values() for n in values})
    for name in names:
        execute([compiler, *flags, "-I", src, "-c", src / f"{name}.for",
                 "-o", builddir / f"{name}.o"], builddir, f"compile-{name}")
    for name, values in links.items():
        binary = builddir / f"{name}.exe"
        execute([compiler, *flags, "-o", binary, builddir / "MSSHIM.o",
                 *[builddir / f"{v}.o" for v in values]], builddir, f"link-{name}")
        manifest["binaries"][name] = {"path": str(binary), "sha256": sha(binary)}
    slab_binary = builddir / "original-slab.exe"
    execute([compiler, "-std=legacy", "-O2", "-fno-automatic", "-w", "-o",
             slab_binary, slab_source], builddir, "compile-slab")
    manifest["slab_source"] = {"path": str(slab_source), "sha256": sha(slab_source)}
    manifest["binaries"]["slab"] = {"path": str(slab_binary), "sha256": sha(slab_binary)}
    manifest["flags_degadis"] = flags
    manifest["flags_slab"] = ["-std=legacy", "-O2", "-fno-automatic", "-w"]
    save(out / "build-manifest.json", manifest)
    print("BUILD COMPLETE", flush=True)
    return builddir


def number_rows(raw, mincols=6):
    rows = []
    for line in raw.splitlines():
        parts = line.split()
        if len(parts) >= mincols and all(NUM.fullmatch(p) for p in parts):
            rows.append([float(p.replace("D", "E")) for p in parts])
    return rows


def smoke(out, builddir, slab_examples):
    import numpy as np
    results = []
    for n in range(1, 5):
        work = fresh_dir(out / f"slab-example-{n}")
        shutil.copy2(slab_examples / f"INPR{n}", work / "input")
        elapsed = execute([builddir / "original-slab.exe"], work, "slab")
        pred = work / "predict"
        actual = number_rows(pred.read_text(errors="replace"))
        expected = number_rows((slab_examples / f"OUTPR{n}").read_text(errors="replace"))
        same_shape = [len(r) for r in actual] == [len(r) for r in expected]
        error = max((abs(a-b) / max(abs(b), 1e-8) for r, s in zip(actual, expected)
                     for a, b in zip(r, s)), default=0) if same_shape else None
        # EPA notes small single-precision/compiler differences, especially near zero.
        close_fraction = (float(np.mean([math.isclose(a, b, rel_tol=0.005, abs_tol=1e-4)
                          for r, s in zip(actual, expected) for a, b in zip(r, s)]))
                          if same_shape else 0.0)
        results.append(dict(model="SLAB", case=f"INPR{n}", seconds=elapsed,
                            output_sha256=sha(pred), same_numeric_shape=same_shape,
                            numeric_rows=len(actual), close_fraction=close_fraction,
                            max_relative_difference=error))
    cases = ROOT / "reference" / "testcases"
    for name in ("b9", "b9t", "ex1", "ex2", "ex3"):
        work = fresh_dir(out / f"degadis-example-{name}")
        for path in cases.iterdir():
            if path.stem.lower() == name or path.name.lower().startswith("example."):
                shutil.copy2(path, work / path.name.lower())
        for suffix in ("er1", "er2", "er3"):
            shutil.copy2(cases / f"EXAMPLE.{suffix.upper()}", work / f"{name}.{suffix}")
        elapsed = 0.0
        if name.startswith("ex"):
            elapsed += execute([builddir / "jetplu.exe", name], work, "jetplu")
        # Supplied EPA INP decks independently exercise the ground solver.
        if name != "ex1":
            elapsed += execute([builddir / "deg1.exe", name], work, "deg1")
            elapsed += execute([builddir / ("deg2.exe" if name == "b9t" else "deg2s.exe"), name], work, "deg2")
            if name == "b9t":
                elapsed += execute([builddir / "deg3.exe", name], work, "deg3")
        files = [p for p in (work / f"{name}.scl", work / f"{name}.sr3", work / f"{name}.out") if p.exists()]
        results.append(dict(model="DEGADIS", case=name, seconds=elapsed,
                            generated_files={p.name: sha(p) for p in files},
                            status="executed; golden comparison recorded separately"))
    save(out / "standard-example-results.json", results)
    print(json.dumps(results, indent=2), flush=True)
    return results


def f10(value):
    for precision in range(8, -1, -1):
        result = f"{value:10.{precision}f}"
        if len(result) <= 10 and (float(result) != 0 or value == 0):
            return result
    raise ValueError(value)


def slab_deck(path, *, rate, diameter, wind, initial_liquid_fraction, duration=600,
              averaging=60, source_temperature=20.369):
    values = [0.00201588, 14300, 20.369, initial_liquid_fraction, 445000, 9700,
              70.8, -1, 0, source_temperature, rate, math.pi * diameter**2 / 4,
              duration, 0, 0.5, averaging, 250, 0.1, 1, 1.8, 0,
              0.001, 10, wind, 277.15, 90, 4, -1]
    path.write_text("    2\n    1\n" + "\n".join(f10(v) for v in values) + "\n", encoding="ascii")
    return dict(zip(("mw", "cp_gas", "boiling_K", "liquid_fraction", "latent_J_kg",
                     "cp_liquid", "rho_liquid", "spb", "spc", "source_K", "rate_kg_s",
                     "area_m2", "duration_s", "instant_mass", "height_m", "averaging_s",
                     "max_x", "z1", "z2", "z3", "z4", "roughness", "wind_ref_m",
                     "wind", "ambient_K", "RH", "stability", "sentinel"), values))


def slab_parameters(raw):
    import numpy as np
    lines = raw.splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip().startswith("x") and "cc(x)" in line)
    rows = []
    for line in lines[start+1:]:
        parts = line.split()
        if len(parts) != 10:
            break
        try:
            rows.append([float(p) for p in parts])
        except ValueError:
            break
    table = np.array(rows)
    if len(table) < 3 or not np.isfinite(table).all() or (np.diff(table[:, 0]) < 0).any():
        raise ValueError("Invalid original SLAB contour table")
    return table


def slab_at(table, x, y, z):
    import numpy as np
    if not table[0, 0] <= x <= table[-1, 0]:
        return None
    cc, b, beta, zc, sig, t, xc, bx, betax = [float(np.interp(x, table[:, 0], table[:, i])) for i in range(1, 10)]
    if min(beta, sig, betax) <= 0:
        return None
    cross = math.erf((y+b)/(math.sqrt(2)*beta))-math.erf((y-b)/(math.sqrt(2)*beta))
    vertical = math.exp(-0.5*((z-zc)/sig)**2)+math.exp(-0.5*((z+zc)/sig)**2)
    # Maximise temporal longitudinal factor at cloud-centre passage (xc=x).
    longitudinal = 2*math.erf(bx/(math.sqrt(2)*betax))
    return 100*cc*longitudinal*cross*vertical


def metrics(rows):
    import numpy as np
    o = np.array([r["observed_vol_pct"] for r in rows])
    p = np.array([r["predicted_vol_pct"] for r in rows])
    positive = o > 0
    logarithmic = positive & (p > 0)
    return {"n": len(rows), "n_observed_positive": int(positive.sum()),
            "MAE_vol_pct_points": float(np.mean(abs(p-o))),
            "RMSE_vol_pct_points": float(np.sqrt(np.mean((p-o)**2))),
            "MAPE_positive_pct": float(100*np.mean(abs(p[positive]-o[positive])/o[positive])),
            "FAC2_positive": float(np.mean((p[positive] >= 0.5*o[positive]) & (p[positive] <= 2*o[positive]))),
            "MG_observed_over_predicted": float(np.exp(np.mean(np.log(o[logarithmic]/p[logarithmic])))) if logarithmic.any() else None}


def ffi(out, builddir):
    from degali.validation import spadeadam
    from audit_lh2_paper_baseline import _ffi_trajectory, _source_coordinates
    arcs, sensors, run_rows = [], [], []
    for trial in spadeadam.load():
        if trial.test not in (4, 6):
            continue
        start = time.perf_counter()
        trajectory = _ffi_trajectory(trial, wind=trial.wind_low)
        run_rows.append(dict(test=trial.test, model="DEGALI", seconds=time.perf_counter()-start,
                             operator="steady 60s profile; field peak comparison is conditional"))
        tables = {"DEGALI": None}
        for fraction in (() if builddir is None else (1.0, 0.8, 0.5, 0.0)):
            model = f"SLAB-liquid-{fraction:g}"
            work = fresh_dir(out / f"ffi-{trial.test}-{model}")
            deck = slab_deck(work / "input", rate=trial.rate, diameter=trial.orifice,
                             wind=trial.wind_low, initial_liquid_fraction=fraction)
            save(work / "input-contract.json", dict(**deck,
                 interpretation="conditional source-state bracket, not calibrated to sensors",
                 duration_status="600s assumed; not an extracted experimental duration",
                 property_status="declared constant H2 engineering properties; model-form diagnostic"))
            try:
                seconds = execute([builddir / "original-slab.exe"], work, "slab")
                tables[model] = slab_parameters((work / "predict").read_text(errors="replace"))
                run_rows.append(dict(test=trial.test, model=model, seconds=seconds, status="computed"))
            except (RuntimeError, ValueError, StopIteration, subprocess.TimeoutExpired) as exc:
                run_rows.append(dict(test=trial.test, model=model, status=str(exc)))
        for model, table in tables.items():
            for radius in trial.radii():
                obs = trial.arc(radius)
                pred = [trajectory.concentration_at(radius, 0, z) if table is None else slab_at(table, radius, 0, z) for z in obs]
                if pred and all(p is not None for p in pred):
                    arcs.append(dict(test=trial.test, model=model, radius_m=radius,
                                     observed_vol_pct=max(obs.values()), predicted_vol_pct=max(pred),
                                     operator="arc envelope at observed heights; 60s model vs measured peak"))
            for reading in trial.readings:
                if reading.over_range:
                    continue
                x, y = _source_coordinates(reading, trial.wind_direction)
                if x <= 0:
                    continue
                pred = trajectory.concentration_at(x, y, reading.height) if table is None else slab_at(table, x, y, reading.height)
                if pred is not None:
                    sensors.append(dict(test=trial.test, model=model, sensor=reading.sensor,
                        x_m=x, y_m=y, z_m=reading.height, observed_vol_pct=reading.peak,
                        predicted_vol_pct=pred, operator="fixed sensor; 60s model vs measured peak"))
    csv_out(out / "ffi-arc-comparison.csv", arcs)
    csv_out(out / "ffi-sensor-comparison.csv", sensors)
    summary = {"interpretation": "source-state and temporal-operator diagnostic; not a matched accuracy ranking",
               "original_DEGADIS_FFI": "not applicable: original JETPLU is vertical; no measured equivalent ground source",
               "runs": run_rows, "metrics": []}
    for operator, records in (("arc_envelope", arcs), ("fixed_sensor", sensors)):
        for model in sorted({r["model"] for r in records}):
            for test in (4, 6, "pooled"):
                selected = [r for r in records if r["model"] == model and (test == "pooled" or r["test"] == test)]
                if selected:
                    summary["metrics"].append(dict(model=model, test=test, operator=operator, **metrics(selected)))
    save(out / "ffi-results.json", summary)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    for ax, test in zip(axes, (4, 6)):
        rows = [r for r in arcs if r["test"] == test and r["model"] == "DEGALI"]
        x = [r["radius_m"] for r in rows]
        ax.plot(x, [r["observed_vol_pct"] for r in rows], "ko-", label="Observed arc peak")
        ax.plot(x, [r["predicted_vol_pct"] for r in rows], "s--", label="DEGALI, 60 s profile")
        ax.set(xlabel="Distance (m)", ylabel="H2 concentration (vol%)",
               title=f"FFI Test {test}", ylim=(0, 23))
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    fig.suptitle("Conditional arc-envelope diagnostic; original Fortran execution blocked")
    fig.savefig(out / "ffi-degali-arc-diagnostic.png", dpi=200)
    plt.close(fig)
    for row in summary["metrics"]:
        if row["operator"] == "arc_envelope":
            print(json.dumps(row), flush=True)
    return summary


def prepare_ffi(out):
    """Materialise native SLAB decks without attempting a blocked executable."""
    from degali.validation import spadeadam
    contracts = []
    for trial in spadeadam.load():
        if trial.test not in (4, 6):
            continue
        for fraction in (1.0, 0.8, 0.5, 0.0):
            work = fresh_dir(out / f"prepared-ffi-{trial.test}-liquid-{fraction:g}")
            deck = slab_deck(work / "input", rate=trial.rate, diameter=trial.orifice,
                             wind=trial.wind_low, initial_liquid_fraction=fraction)
            contracts.append(dict(test=trial.test, path=str(work / "input"), sha256=sha(work / "input"),
                parameters=deck, source_status="liquid-fraction sensitivity, not measured post-flash state",
                duration_status="600 s assumed, not extracted experimental duration",
                properties_status="constant engineering properties, not independently qualified",
                operator_status="60 s model averaging vs experimental sensor peaks; conditional only",
                execution_status="not executed"))
    save(out / "prepared-slab-input-contracts.json", contracts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", type=Path, required=True)
    parser.add_argument("--slab-source", type=Path, required=True)
    parser.add_argument("--slab-examples", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--skip-build", action="store_true")
    parser.add_argument("--degali-only", action="store_true",
                        help="Compute DEGALI while native references are unavailable; no substitute reference scores")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.degali_only:
        prepare_ffi(out)
        ffi(out, None)
        save(out / "input-provenance.json", {str(p): sha(p) for p in
             (ROOT / "reference/spadeadam/conditions.csv", ROOT / "reference/spadeadam/sensors.csv", Path(__file__))})
        return
    if args.skip_build:
        builddir = out / "build"
    else:
        builddir = build(out, args.compiler.resolve(), args.slab_source.resolve())
    try:
        smoke(out, builddir, args.slab_examples.resolve())
    except OSError as exc:
        save(out / "execution-failure.json", {"stage": "standard_examples",
             "error_type": type(exc).__name__, "winerror": getattr(exc, "winerror", None),
             "message": str(exc), "original_model_results_available": False})
        raise
    ffi(out, builddir)
    save(out / "input-provenance.json", {str(p): sha(p) for p in
         (ROOT / "reference/spadeadam/conditions.csv", ROOT / "reference/spadeadam/sensors.csv", Path(__file__))})


if __name__ == "__main__":
    main()
