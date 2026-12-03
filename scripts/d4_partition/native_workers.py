"""Native RAS Mapper property-table recomputes of one J oracle case at chosen worker limits (D-4).

Stages the case's ``src`` and ``pristine`` folders from ``ORACLE_ROOT`` to a local work folder
once, then, for each requested worker limit, restores the pristine geometry HDF and runs
``RasMap.recompute_property_tables`` with the managed worker pool forced to that limit
(``COMPlus_ThreadPool_ForceMin/MaxWorkerThreads``, through RAS Commander's own
``_native_worker_environment.worker_environment``). Each result is kept as
``runs/run-<k>-w<limit>.hdf`` and summarized in ``runs.jsonl`` (Composite LC cell datasets'
SHA-256 and the native stage lines).

Usage (with a RAS Commander environment, e.g. `a local work folder`):
    python scripts/d4_partition/native_workers.py be-g01-clcmfn a local work folder \\
        --limits 1 2 4 8 1 2 4 8
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import shutil
import subprocess
import sys
import time
from pathlib import Path
from unittest.mock import patch

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT, require_local, stage_tree  # noqa: E402

class Collector(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.extend(record.getMessage().splitlines())


def dataset_hashes(hdf: Path) -> dict:
    out = {}
    with h5py.File(hdf, "r") as f:
        root = f["Geometry/2D Flow Areas"]
        for area, g in root.items():
            if not isinstance(g, h5py.Group):
                continue
            rec = {}
            def visit(name, obj):
                if isinstance(obj, h5py.Dataset):
                    rec[name] = hashlib.sha256(obj[()].tobytes()).hexdigest()
            g.visititems(visit)
            out[area] = rec
        out["_file_version"] = f.attrs.get("File Version", b"").decode(errors="replace")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("work", type=Path)
    ap.add_argument("--project", default="BaldEagleDamBrk")
    ap.add_argument("--geom", default="g01")
    ap.add_argument("--version", default="7.0.1")
    ap.add_argument("--limits", nargs="+", type=int, default=[1, 2, 4, 8])
    ap.add_argument("--timeout", type=int, default=3600)
    ap.add_argument("--processors", type=int, nargs="+",
                    help="DOTNET_PROCESSOR_COUNT per run (the processor count the native process sees); one value, or one per limit")
    a = ap.parse_args()

    from ras_commander import RasMap, _native_worker_environment

    work = require_local(a.work, "D-4 native work folder")
    src_nas = ORACLE_ROOT / a.case
    if not (work / "src").exists():
        work.mkdir(parents=True, exist_ok=True)
        stage_tree(src_nas / "src", work / "src", exclude_files=["*.oracle.hdf", "*.pc.hdf"])
        stage_tree(src_nas / "pristine", work / "pristine")
    name = f"{a.project}.{a.geom}"
    prj = work / "src" / f"{a.project}.prj"
    g_text = work / "src" / name
    g_hdf = work / "src" / f"{name}.hdf"
    pristine = work / "pristine" / f"{name}.hdf"
    runs = work / "runs"
    runs.mkdir(exist_ok=True)
    existing = sorted(runs.glob("run-*.hdf"))
    k0 = len(existing)

    build = _native_worker_environment.worker_environment
    real_run = subprocess.run

    procs = a.processors or [None]
    if len(procs) == 1:
        procs = procs * len(a.limits)
    for i, (limit, nproc) in enumerate(zip(a.limits, procs), start=k0 + 1):
        shutil.copy2(pristine, g_hdf)
        applied: dict = {}

        def env(_default, limit=limit, applied=applied, nproc=nproc):
            e = build(limit)
            if nproc is not None:
                e["DOTNET_PROCESSOR_COUNT"] = str(nproc)
            applied.update({k: v for k, v in e.items() if k.casefold().startswith(("complus_threadpool_forc", "dotnet_processor_count"))})
            return e

        def run_with_timeout(*args, **kw):
            if kw.get("timeout") == 1800:
                kw["timeout"] = a.timeout
            return real_run(*args, **kw)

        lg = logging.getLogger("ras_commander._landcover_native")
        col = Collector()
        lg.addHandler(col)
        t0 = time.perf_counter()
        try:
            with patch.object(_native_worker_environment, "worker_environment", env), \
                    patch.object(subprocess, "run", run_with_timeout):
                RasMap.recompute_property_tables(prj, g_text, hecras_version=a.version)
        finally:
            lg.removeHandler(col)
        wall = time.perf_counter() - t0
        if len(applied) != (2 if nproc is None else 3):
            raise RuntimeError(f"worker limit not applied: {applied}")
        out = runs / (f"run-{i}-w{limit}.hdf" if nproc is None else f"run-{i}-w{limit}-p{nproc}.hdf")
        shutil.copy2(g_hdf, out)
        rec = {"run": i, "version": a.version, "limit": limit, "processors": nproc, "environment": applied, "wall_s": round(wall, 2),
               "file": out.name, "native_stage_lines": [ln for ln in col.lines if "sec" in ln][:50],
               "datasets": dataset_hashes(out)}
        with (work / "runs.jsonl").open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        n = rec["datasets"].get("BaldEagleCr", {}).get("Cells Center Manning's n", "?")
        print(f"run {i} limit {limit} processors {nproc}: {wall:.1f} s, cell n {n[:16]}", flush=True)


if __name__ == "__main__":
    main()
