"""Control: does HEC-RAS 7.0.2 read the stored structure tables or recompute them at plan compute?

Copies the pruned source of an existing ``hecras_check.py`` workspace to ``control``, writes a
geometry HDF whose ``Default Weir Connectivity`` stations (and, when present, ``2DBR Cells``
high chords) are perturbed by a known amount, runs the plan through ``RasCmdr.compute_plan``
(``Run HTab= 0``, the owned-only dialog watchdog answering the preprocessor prompt, a
runtime cap), and reports, for each perturbed dataset, whether
the geometry HDF after the run still holds the perturbed values, holds the native values again,
or neither. A short ``--max-runtime`` is enough: Ras.exe rewrites the geometry HDF before the
unsteady computation starts.

Usage::

    python hecras_control.py <work dir from hecras_check.py> <native g.hdf> <receipt.json>
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import time

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from write_back import GROUP  # noqa: E402

VERSION = "7.0.2"
SHIFT = 0.5  # ft added to every perturbed value


def perturb(native: Path, out: Path) -> list[str]:
    shutil.copyfile(native, out)
    changed = []
    with h5py.File(out, "r+") as f:
        g = f[GROUP]
        for name, field in (("Default Weir Connectivity", "Station"), ("2DBR Cells", "High Chord")):
            if name in g:
                data = g[name][()]
                data[field] = data[field] + np.float32(SHIFT)
                g[name][...] = data
                changed.append(name)
    return changed


def state(path: Path, native: Path, names: list[str]) -> dict:
    out = {}
    with h5py.File(path, "r") as a, h5py.File(native, "r") as n:
        for name in names:
            key = f"{GROUP}/{name}"
            if key not in a:
                out[name] = "absent"
                continue
            x, y = a[key][()], n[key][()]
            if x.tobytes() == y.tobytes():
                out[name] = "native values (recomputed or restored)"
            elif x.shape == y.shape:
                out[name] = "perturbed values kept (read from the HDF)"
            else:
                out[name] = f"neither ({x.shape} rows, native {y.shape})"
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work", type=Path)
    ap.add_argument("native", type=Path)
    ap.add_argument("receipt", type=Path)
    ap.add_argument("--max-runtime", type=float, default=1800.0)
    args = ap.parse_args()
    check = json.loads((args.work.parent / f"{args.work.name}-receipt.json").read_text())
    plan, geom = check["plan"], check["geometry"]
    project = args.work / "control"
    if project.exists():
        raise SystemExit(f"{project} exists")
    from ras_commander import RasCmdr, RasPlan, init_ras_project

    shutil.copytree(args.work / "source", project)
    prj = next(p for p in project.glob("*.prj") if p.read_text(errors="replace").startswith("Proj Title="))
    geom_hdf = project / f"{prj.stem}.{geom}.hdf"
    names = perturb(args.native, geom_hdf)
    now = time.time_ns()
    os.utime(geom_hdf, ns=(now, now))
    before = state(geom_hdf, args.native, names)
    ras = init_ras_project(project, VERSION, hide_intro=True)
    RasPlan.update_run_flags(plan, geometry_preprocessor=False, ras_object=ras)
    started = time.time()
    result = RasCmdr.compute_plan(plan, ras_object=ras, force_rerun=True, dialog_watchdog=True,
                                  max_runtime=args.max_runtime)
    rec = {
        "project": str(project), "plan": plan, "perturbed": names, "shift_ft": SHIFT,
        "elapsed_s": round(time.time() - started, 1),
        "success": bool(getattr(result, "success", result)),
        "error": str(getattr(result, "error", "")),
        "geometry_hdf_rewritten": os.stat(geom_hdf).st_mtime_ns != now,
        "before_run": before,
        "after_run": state(geom_hdf, args.native, names),
        "data_errors": {p.name: p.read_text(errors="replace")[-2000:]
                        for p in project.glob("*data_errors*")},
    }
    plan_hdf = project / f"{prj.stem}.p{plan}.hdf"
    if plan_hdf.exists():
        rec["plan_hdf"] = state(plan_hdf, args.native, names)
    args.receipt.write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps(rec, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
