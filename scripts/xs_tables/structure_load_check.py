"""Check that HEC-RAS 7.0.2 computes a plan from engine-written structure tables.

Clean copies of a single-plan project are made under a D: workspace:
``native`` keeps its native geometry HDF, ``engine`` gets the structure
write-back output (``structure_write_back.py``) with the native file's
modification time, and the optional ``control`` gets the engine file with
every culvert headwater raised by ``--control-offset`` feet. In each copy the
plan is set, through RAS Commander, to ``Run HTab= -1`` and
``UNET Use Existing IB Tables= -1``: the geometry preprocessor runs, but the
unsteady solver must take the structure tables from the geometry HDF instead
of recomputing them. Each plan runs through ``RasCmdr.compute_plan`` with the
dialog watchdog off (or, with ``--watchdog``, on: from PR #924 it acts only on
processes it started) and a runtime cap, one at a time.

The receipt records each run's result and wall time, the structure-table
digests of the geometry HDF before and after the run (unchanged means HEC-RAS
kept the written tables), the plan HDF's structure tables against the written
ones, and every ``Results`` dataset of the engine and control plan HDFs
against native, byte for byte.

Usage (with a RAS Commander environment)::

    python scripts/xs_tables/structure_load_check.py SOURCE_PROJECT PLAN WRITTEN_G_HDF WORK_DIR RECEIPT.json
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hecras_load_check import digests  # noqa: E402

TABLES = ("Geometry/Structures/Property Tables",)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("source", type=Path)
    ap.add_argument("plan")
    ap.add_argument("written", type=Path)
    ap.add_argument("work", type=Path)
    ap.add_argument("receipt", type=Path)
    ap.add_argument("--version", default="7.0.2")
    ap.add_argument("--max-runtime", type=float, default=1800.0)
    ap.add_argument("--watchdog", action="store_true",
                    help="run with RAS Commander's dialog watchdog (owned processes only from PR #924)")
    ap.add_argument("--control-offset", type=float, default=0.0,
                    help="also run a control whose culvert headwaters are raised by this many feet")
    args = ap.parse_args()
    if args.work.resolve().drive.upper() != "D:":
        raise SystemExit("run HEC-RAS on D: only")
    if args.work.exists():
        raise SystemExit(f"{args.work} exists; use a new workspace")
    from ras_commander import RasCmdr, RasPlan, init_ras_project
    import ras_commander

    rec: dict = {"source": str(args.source), "plan": args.plan, "written": str(args.written),
                 "ras_commander": ras_commander.__version__, "runs": {}}
    ignore = shutil.ignore_patterns("*.bak", "*.p[0-9][0-9].hdf", "*.computeMsgs.txt", "*.tmp.hdf")
    names = ["native", "engine"] + (["control"] if args.control_offset else [])
    written_tables = digests(args.written, TABLES)
    for name in names:
        project = args.work / name
        shutil.copytree(args.source, project, ignore=ignore)
        ras = init_ras_project(project, args.version)
        plan_row = ras.plan_df[ras.plan_df["plan_number"] == args.plan].iloc[0]
        plan_path = Path(plan_row["full_path"])
        geom_hdf = Path(str(RasPlan.get_geom_path(plan_row["geometry_number"], ras_object=ras)) + ".hdf")
        if name in ("engine", "control"):
            stat = geom_hdf.stat()
            shutil.copyfile(args.written, geom_hdf)
            if name == "control":
                with h5py.File(geom_hdf, "r+") as f:
                    for group in f[TABLES[0]].values():
                        values = group["Values"][...]
                        values[:, 1] += args.control_offset
                        group["Values"][...] = values
            os.utime(geom_hdf, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        RasPlan.set_geom_preprocessor(str(plan_path), run_htab=-1, use_ib_tables=-1, ras_object=ras)
        flags = sorted(line.replace(" ", "") for line in plan_path.read_text(errors="replace").splitlines()
                       if line.startswith(("Run HTab=", "UNET Use Existing IB Tables=")))
        if flags != ["RunHTab=-1", "UNETUseExistingIBTables=-1"]:
            raise SystemExit(f"{plan_path}: unexpected switches {flags}")
        before = digests(geom_hdf, TABLES)
        start = time.perf_counter()
        result = RasCmdr.compute_plan(args.plan, ras_object=ras, force_rerun=True,
                                      dialog_watchdog=args.watchdog, max_runtime=args.max_runtime)
        wall = time.perf_counter() - start
        after = digests(geom_hdf, TABLES)
        plan_hdf = project / f"{ras.project_name}.p{args.plan}.hdf"
        run = {"project": str(project), "geometry_hdf": str(geom_hdf), "flags": flags,
               "success": bool(getattr(result, "success", result)), "wall_seconds": wall,
               "structure_tables_unchanged_by_run": before == after,
               "geometry_structure_tables_equal_written": after == written_tables,
               "plan_hdf_exists": plan_hdf.exists()}
        if plan_hdf.exists():
            plan_tables = digests(plan_hdf, TABLES)
            run["plan_structure_tables_equal_geometry"] = plan_tables == after
            run["results_digests"] = digests(plan_hdf, ["Results"])
            with h5py.File(plan_hdf, "r") as f:
                msgs = f.get("Results/Summary/Compute Messages (text)")
                if msgs is not None:
                    v = msgs[()]
                    v = v[0] if hasattr(v, "shape") and v.shape else v
                    run["compute_messages"] = v.decode("utf-8", "replace") if isinstance(v, bytes) else str(v)
        rec["runs"][name] = run
    nd = rec["runs"]["native"].pop("results_digests", {})
    for name in names[1:]:
        ed = rec["runs"][name].pop("results_digests", {})
        rec[f"{name}_results_datasets_different"] = sorted(k for k in nd.keys() | ed.keys() if nd.get(k) != ed.get(k))
    rec["results_datasets"] = len(nd)
    args.receipt.write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in rec.items() if k != "runs"}, indent=2))
    print({n: {k: r.get(k) for k in ("success", "wall_seconds", "structure_tables_unchanged_by_run",
                                      "geometry_structure_tables_equal_written",
                                      "plan_structure_tables_equal_geometry")}
           for n, r in rec["runs"].items()})
    engine_diff = [k for k in rec["engine_results_datasets_different"] if "Compute" not in k]
    return 0 if all(r["success"] for r in rec["runs"].values()) and not engine_diff else 1


if __name__ == "__main__":
    sys.exit(main())
