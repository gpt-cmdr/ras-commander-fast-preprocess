r"""Build native HEC-RAS 7.0.2 2D-structure references, two independent runs per case.

Each case is extracted from ``RasExamples`` into its own folder on a local disk. The copy's
``.prj`` is pruned to the target plan, its geometry and its flow file, because
``GeomPreprocessor.run_geometry_preprocessor`` launches ``Ras.exe -c <prj> <plan>`` and Ras.exe
then computes the ``.prj``'s first plan rather than the requested one (ras-commander defect
candidate, 2D-structure study section 0). The native geometry preprocessor then runs through
RAS Commander, geometry only, with one managed worker. One native job runs at a time.

Retained per case and run, under ``<fixtures>/<case>/run<N>/``:

- ``native.g##.hdf``: the geometry HDF that 7.0.2 wrote (Ras.exe text conversion, RAS Mapper
  completion and RasGeomPreprocess);
- ``native.p##.hdf`` or ``native.p##.tmp.hdf`` when written (breach names, widths, slopes);
- ``run.json``: the RAS Commander result, timings and SHA-256 of the retained files.

``compare`` checks that the two runs of each case hold the same bytes in every dataset under
``Geometry/`` (and ``Plan Data/Breach Data``), and lists any dataset that differs.

Usage (the ras-commander environment)::

    python build_fixtures.py run <scratch> <fixtures> [--case bald-p05 ...]
    python build_fixtures.py compare <fixtures>
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import time

CASES = {
    "bald-p01": ("BaldEagleCrkMulti2D", "01"),
    "bald-p03": ("BaldEagleCrkMulti2D", "03"),
    "bald-p04": ("BaldEagleCrkMulti2D", "04"),
    "bald-p05": ("BaldEagleCrkMulti2D", "05"),
    "bald-p18": ("BaldEagleCrkMulti2D", "18"),
    "muncie-p03": ("Muncie", "03"),
    "muncie-p04": ("Muncie", "04"),
}
VERSION = "7.0.2"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def require_local(path):
    drive = Path(path).resolve().drive.upper()
    if drive.startswith("\\\\") or drive in {"H:", "I:", "R:", "T:"}:
        raise SystemExit(f"refusing a HEC-RAS work folder on a network share: {path}")


def prune_prj(project, plan):
    """Keep only the target plan, its geometry and its flow file in the copy's .prj."""
    prj = next(p for p in project.glob("*.prj") if p.read_text(errors="replace").startswith("Proj Title="))
    plan_file = next(project.glob(f"*.p{plan}"))
    text = plan_file.read_text(errors="replace").splitlines()
    geom = next(line.split("=", 1)[1].strip() for line in text if line.startswith("Geom File="))
    flow = next(line.split("=", 1)[1].strip() for line in text if line.startswith("Flow File="))
    keep = {f"Plan File=p{plan}", f"Geom File={geom}"}
    keep.add(f"Unsteady File={flow}" if flow.startswith("u") else f"Flow File={flow}")
    lines = []
    for line in prj.read_text(errors="replace").splitlines():
        key = line.split("=", 1)[0]
        if key in {"Plan File", "Geom File", "Unsteady File", "Flow File", "Steady File",
                   "Quasi-Steady File", "Sediment File", "Water Quality File"}:
            if line.strip() not in keep:
                continue
        if key == "Current Plan":
            line = f"Current Plan=p{plan}"
        lines.append(line)
    prj.write_text("\r\n".join(lines) + "\r\n")
    return prj, geom


def run_case(name, scratch, fixtures, trial):
    from ras_commander import GeomPreprocessor, RasExamples, init_ras_project

    project_name, plan = CASES[name]
    work = scratch / f"{name}-run{trial}"
    if work.exists():
        raise SystemExit(f"{work} exists; use a fresh scratch folder")
    extracted = Path(RasExamples.extract_project(project_name, suffix=f"s1-{name}-run{trial}",
                                                 output_path=scratch))
    extracted.rename(work)
    prj, geom = prune_prj(work, plan)
    ras = init_ras_project(work, VERSION, hide_intro=True)
    started = time.time()
    result = GeomPreprocessor.run_geometry_preprocessor(
        plan, ras_object=ras, max_wait=1800, geometry_only=True, native_worker_threads=1)
    elapsed = time.time() - started
    out = fixtures / name / f"run{trial}"
    out.mkdir(parents=True, exist_ok=False)
    retained = {}
    stem = prj.stem
    sources = [(work / f"{stem}.{geom}.hdf", f"native.{geom}.hdf")]
    for suffix in (f"p{plan}.hdf", f"p{plan}.tmp.hdf"):
        sources.append((work / f"{stem}.{suffix}", f"native.{suffix}"))
    for src, dst in sources:
        if src.is_file():
            shutil.copy2(src, out / dst)
            retained[dst] = sha256(out / dst)
    record = {
        "case": name, "project": project_name, "plan": plan, "geometry": geom,
        "trial": trial, "version": VERSION, "work": str(work), "elapsed_s": round(elapsed, 1),
        "success": bool(result), "result": {k: str(v) for k, v in vars(result).items()}
        if hasattr(result, "__dict__") else str(result),
        "retained": retained,
    }
    (out / "run.json").write_text(json.dumps(record, indent=2))
    print(f"{name} run{trial}: success={bool(result)} {elapsed:.0f} s retained={list(retained)}",
          flush=True)
    if not result:
        error = str(getattr(result, "error", result))
        # ras-commander's owned-child wait can report exit status None for a RasGeomPreprocess
        # child that exited before psutil opened its handle (defect candidate). Accept that one
        # outcome only when Ras.exe exited 0, nothing timed out and the products exist; the
        # two-run bitwise comparison then checks the products.
        benign = (error.startswith("GEOMETRY_PROCESS_COMPLETION_UNVERIFIED: preprocessing child")
                  and error.endswith("exit status None")
                  and getattr(result, "return_code", None) == 0
                  and not getattr(result, "timed_out", True)
                  and has_products(out / f"native.{geom}.hdf"))
        record["accepted_exit_status_none"] = benign
        (out / "run.json").write_text(json.dumps(record, indent=2))
        if not benign:
            raise SystemExit(f"{name} run{trial} failed: {error}")
        print(f"{name} run{trial}: accepted despite the exit-status-None report", flush=True)


def has_products(path):
    import h5py
    with h5py.File(path, "r") as f:
        return (f.attrs.get("File Version") == b"HEC-RAS 7.0.2 October 2026"
                and "Geometry/GeomPreprocess" in f and "Geometry/Structures/Attributes" in f)


def inventory(path):
    import h5py
    out = {}
    with h5py.File(path, "r") as f:
        def visit(key, obj):
            if isinstance(obj, h5py.Dataset) and (key.startswith("Geometry/")
                                                   or key.startswith("Plan Data/Breach")):
                out[key] = (obj.shape, str(obj.dtype), obj[()].tobytes())
        f.visititems(visit)
    return out


def compare(fixtures):
    report = {}
    for case in sorted(p for p in fixtures.iterdir() if p.is_dir()):
        runs = sorted(case.glob("run*"))
        if len(runs) != 2:
            report[case.name] = {"status": f"{len(runs)} runs"}
            continue
        row = {}
        for first in sorted(runs[0].glob("native.*.hdf")):
            second = runs[1] / first.name
            a, b = inventory(first), inventory(second)
            differ = sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k))
            row[first.name] = {"datasets": len(a), "differ": differ}
        report[case.name] = row
    print(json.dumps(report, indent=2))
    (fixtures / "run-comparison.json").write_text(json.dumps(report, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    run = sub.add_parser("run")
    run.add_argument("scratch", type=Path)
    run.add_argument("fixtures", type=Path)
    run.add_argument("--case", action="append", choices=sorted(CASES))
    run.add_argument("--trials", type=int, nargs="+", default=[1, 2])
    cmp_ = sub.add_parser("compare")
    cmp_.add_argument("fixtures", type=Path)
    args = parser.parse_args()
    if args.cmd == "compare":
        compare(args.fixtures)
        return
    require_local(args.scratch)
    args.scratch.mkdir(parents=True, exist_ok=True)
    for name in args.case or list(CASES):
        for trial in args.trials:
            run_case(name, args.scratch, args.fixtures, trial)


if __name__ == "__main__":
    sys.exit(main())
