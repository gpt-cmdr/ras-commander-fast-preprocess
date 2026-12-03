"""Check that HEC-RAS 7.0.2 computes a plan from engine-written 1D tables.

Two clean copies of a project are made under a local workspace (D: or I:):
``native`` keeps its native preprocessed geometry HDF, and ``engine`` has its
geometry HDF replaced by the write-back output (``write_back.py``) with the
native file's modification time. In both copies the plan's geometry
preprocessor is switched off (``Run HTab= 0``) through RAS Commander, so the
solver must read the stored 1D tables instead of recomputing them. Each plan
runs through ``RasCmdr.compute_plan`` with the dialog watchdog off (it would scan
every ``Ras.exe`` on the host, including other users' runs) and a runtime cap.

The receipt records each run's result, the 1D table digests of the geometry
HDF before and after the run (unchanged means HEC-RAS did not rewrite them),
the plan HDF's 1D tables against the written geometry, and every dataset under
``Results`` of the two plan HDFs compared byte for byte.

Usage (with a RAS Commander environment)::

    python scripts/xs_tables/hecras_load_check.py SOURCE_PROJECT PLAN WRITTEN_G_HDF WORK_DIR RECEIPT.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

GROUPS = ("Geometry/Cross Sections/Property Tables",
          "Geometry/Cross Sections/Flow Distribution",
          "Geometry/GeomPreprocess/XSEC Properties",
          # Compiled connectivity and storage-area products (workstream S2).
          "Geometry/GeomPreprocess/IBC_CON", "Geometry/GeomPreprocess/NODE2ICS",
          "Geometry/GeomPreprocess/Node Info", "Geometry/GeomPreprocess/Reach Connections",
          "Geometry/GeomPreprocess/Skyline", "Geometry/GeomPreprocess/Storage Areas",
          "Geometry/Storage Areas")


def digests(path: Path, prefixes) -> dict[str, str]:
    out = {}
    with h5py.File(path, "r") as f:
        for prefix in prefixes:
            if prefix not in f:
                continue
            def visit(name, obj, prefix=prefix):
                if isinstance(obj, h5py.Dataset):
                    a = obj[()]
                    b = a.tobytes() if isinstance(a, np.ndarray) else repr(a).encode()
                    out[f"{prefix}/{name}"] = hashlib.sha256(str(obj.dtype).encode() + str(obj.shape).encode() + b).hexdigest()
            f[prefix].visititems(visit)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("source", type=Path)
    ap.add_argument("plan")
    ap.add_argument("written", type=Path)
    ap.add_argument("work", type=Path)
    ap.add_argument("receipt", type=Path)
    ap.add_argument("--version", default="7.0.2")
    ap.add_argument("--max-runtime", type=float, default=3600.0, help="seconds per run")
    args = ap.parse_args()
    if args.work.resolve().drive.upper() not in ("D:", "I:"):
        raise SystemExit("run HEC-RAS on D: or I: only")
    if args.work.exists():
        raise SystemExit(f"{args.work} exists; use a new workspace")
    from ras_commander import RasCmdr, RasPlan, init_ras_project

    rec: dict = {"source": str(args.source), "plan": args.plan, "written": str(args.written), "runs": {}}
    ignore = shutil.ignore_patterns("*.bak", "_replay.json", "*.p[0-9][0-9].hdf", "*.computeMsgs.txt")
    for name in ("native", "engine"):
        project = args.work / name
        shutil.copytree(args.source, project, ignore=ignore)
        ras = init_ras_project(project, args.version)
        plan_row = ras.plan_df[ras.plan_df["plan_number"] == args.plan].iloc[0]
        geom_hdf = Path(plan_row["Geom Path"] if "Geom Path" in plan_row else "")
        if not geom_hdf.name:
            raise SystemExit("plan_df lacks the geometry path")
        geom_hdf = Path(str(geom_hdf) + ".hdf") if geom_hdf.suffix != ".hdf" else geom_hdf
        if name == "engine":
            stat = geom_hdf.stat()
            shutil.copyfile(args.written, geom_hdf)
            os.utime(geom_hdf, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        RasPlan.update_run_flags(args.plan, geometry_preprocessor=False, ras_object=ras)
        before = digests(geom_hdf, GROUPS)
        result = RasCmdr.compute_plan(args.plan, ras_object=ras, force_rerun=True,
                                      dialog_watchdog=False, max_runtime=args.max_runtime)
        after = digests(geom_hdf, GROUPS)
        plan_hdf = project / f"{ras.project_name}.p{args.plan}.hdf"
        run = {"project": str(project), "geometry_hdf": str(geom_hdf),
               "success": bool(getattr(result, "success", result)),
               "result": {k: (str(v) if not isinstance(v, (int, float, bool, type(None))) else v)
                          for k, v in getattr(result, "__dict__", {}).items() if not k.startswith("_")},
               "geometry_tables_unchanged_by_run": before == after,
               "geometry_tables": len(before), "plan_hdf": str(plan_hdf), "plan_hdf_exists": plan_hdf.exists()}
        if plan_hdf.exists():
            plan_tables = digests(plan_hdf, GROUPS)
            run["plan_tables_equal_geometry_tables"] = plan_tables == after
            run["results_digests"] = digests(plan_hdf, ["Results"])
            with h5py.File(plan_hdf, "r") as f:
                msgs = f.get("Results/Summary/Compute Messages (text)")
                run["compute_messages"] = (msgs[()].decode("utf-8", "replace") if msgs is not None and isinstance(msgs[()], bytes)
                                           else str(msgs[()]) if msgs is not None else None)
        rec["runs"][name] = run
    native, engine = rec["runs"]["native"], rec["runs"]["engine"]
    nd, ed = native.pop("results_digests", {}), engine.pop("results_digests", {})
    differ = sorted(k for k in nd.keys() | ed.keys() if nd.get(k) != ed.get(k))
    rec["results_datasets"] = len(nd)
    rec["results_datasets_different"] = differ
    with h5py.File(native["geometry_hdf"], "r") as a, h5py.File(engine["geometry_hdf"], "r") as b:
        rec["geometry_tables_engine_equal_native"] = digests(Path(native["geometry_hdf"]), GROUPS) == digests(Path(engine["geometry_hdf"]), GROUPS)
    args.receipt.write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in rec.items() if k != "runs"}, indent=2))
    print({n: {k: r[k] for k in ("success", "geometry_tables_unchanged_by_run", "plan_tables_equal_geometry_tables") if k in r}
           for n, r in rec["runs"].items()})
    return 0 if native["success"] and engine["success"] and not differ else 1


if __name__ == "__main__":
    sys.exit(main())
