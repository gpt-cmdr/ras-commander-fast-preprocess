"""Convert a pipe-network project to a native HEC-RAS 7.0.2 geometry through ras-commander.

HEC-RAS stamps the root ``File Version`` of a geometry HDF only when its plan-compute
geometry writer (``Ras.exe``) rewrites the file; a RAS Mapper ``CompleteGeometry`` keeps the
label it found (workstream U, section 5). This script copies the source project to a local
destination, keeps only the selected plan in the copied ``.prj`` (``Ras.exe`` 7.0.2 computes
every listed plan, workstream U section 6), and runs
``GeomPreprocessor.run_geometry_preprocessor`` on HEC-RAS 7.0.2. The result is a project whose
geometry HDF HEC-RAS 7.0.2 has written in its own layout. A JSON receipt records the runtime,
the labels before and after, the pipe attribute columns and the preprocessor result.

The source is never modified. Run it on a local disk: the destination must not exist.
"""
import argparse
import json
from pathlib import Path
import re
import shutil

import h5py

from ras_commander import RasExamples, init_ras_project
from ras_commander.geom import GeomPreprocessor

PIPE_TABLES = ("Geometry/Pipe Conduits/Attributes", "Geometry/Pipe Nodes/Attributes")


def describe(path):
    with h5py.File(path, "r") as f:
        record = {key: f.attrs[key].decode() for key in ("File Type", "File Version") if key in f.attrs}
        for table in PIPE_TABLES:
            if table in f:
                record[table] = list(f[table].dtype.names)
        datasets = []
        f.visititems(lambda name, obj: datasets.append(name)
                     if name.startswith("Geometry/Pipe") and isinstance(obj, h5py.Dataset) else None)
        record["pipe_datasets"] = sorted(datasets)
        record["networks"] = {name: {key: (value.decode() if isinstance(value, bytes) else str(value))
                                     for key, value in group.attrs.items()}
                              for name, group in f.get("Geometry/Pipe Networks", {}).items()
                              if isinstance(group, h5py.Group)}
    return record


def keep_plan(prj, plan):
    lines = prj.read_text(encoding="utf-8", errors="surrogateescape").splitlines(keepends=True)
    kept = [line for line in lines
            if not re.match(r"Plan File=p\d\d", line.strip()) or line.strip() == f"Plan File=p{plan}"]
    kept = [f"Current Plan=p{plan}\n" if line.startswith("Current Plan=") else line for line in kept]
    prj.write_text("".join(kept), encoding="utf-8", errors="surrogateescape")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", help="Source project folder, or 'example:<name>' for RasExamples")
    parser.add_argument("dest", type=Path, help="New local project folder")
    parser.add_argument("plan", help="Two-digit plan number whose geometry to convert")
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--max-wait", type=int, default=1800)
    args = parser.parse_args()
    if args.source.startswith("example:"):
        staging = args.dest.parent / f"{args.dest.name}-example"
        source = RasExamples.extract_project(args.source.split(":", 1)[1], staging)
    else:
        source = Path(args.source)
    shutil.copytree(source, args.dest)
    prj = next(p for p in args.dest.glob("*.prj") if "Proj Title=" in p.read_text(errors="ignore"))
    keep_plan(prj, args.plan)
    ras = init_ras_project(args.dest, "7.0.2", ras_object="new")
    row = ras.plan_df.loc[ras.plan_df["plan_number"] == args.plan].iloc[0]
    geom_hdf = Path(f"{row['Geom Path']}.hdf")
    before = describe(geom_hdf)
    result = GeomPreprocessor.run_geometry_preprocessor(
        args.plan, ras_object=ras, max_wait=args.max_wait, geometry_only=True)
    after = describe(geom_hdf)
    receipt = {
        "source": str(source),
        "dest": str(args.dest),
        "plan": args.plan,
        "geometry_hdf": str(geom_hdf),
        "ras_version": "7.0.2",
        "success": bool(result),
        "result": {key: (value if isinstance(value, (str, int, float, bool, type(None))) else repr(value))
                   for key, value in vars(result).items()} if hasattr(result, "__dict__") else repr(result),
        "before": before,
        "after": after,
    }
    args.receipt.write_text(json.dumps(receipt, indent=2, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"success": receipt["success"], "before": before.get("File Version"),
                      "after": after.get("File Version")}))


if __name__ == "__main__":
    main()
