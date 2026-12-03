"""Run native 7.0.2 geometry completion twice on an isolated copy of any pipe project.

This is the project-generic counterpart of ``build_fixtures.py``. It copies the
source project for each trial, applies an optional named edit, forces a pipe
mesh rebuild and runs ``RasProcess.compute_geometry`` through ras-commander.
The fixture folder receives the edited input, the first successful native HDF,
both native logs and a per-dataset repetition receipt. Every fixture file is
made read-only.
"""
import argparse
import json
from pathlib import Path
import shutil
import stat

import h5py
import numpy as np

from ras_commander import RasProcess

NETWORKS = "Geometry/Pipe Networks"
CONDUITS = "Geometry/Pipe Conduits/Attributes"

# Plan-view widths and shapes for BeaverLake conduits. Conduits 7 and 15 carry the
# network's only interior vertices; wide spans exercise the offset mitre and arc
# construction there. The others cover every accepted shape. Rises stay low enough
# that no single-connection node changes type. Instantaneous conduits 4-6 and
# conduits 12 and 14 stay circular.
BEAVER_SHAPES = {
    0: ("Box", 3.0, 2.0),
    1: ("Ellipse", 4.5, 2.0),
    2: ("Arch", 6.0, 1.25),
    3: ("Semi-Circle", 5.0, 1.25),
    7: ("Box", 14.0, 1.5),
    8: ("Low Arch", 7.0, 1.25),
    9: ("High Arch", 4.0, 2.5),
    10: ("Conspan Arch", 12.0, 2.5),
    11: ("Box", 2.5, 1.5),
    13: ("Conspan Arch", 28.0, 2.0),
    15: ("Ellipse", 18.0, 2.0),
}


def widen(f, path, field, width):
    ds = f[path]
    if ds.dtype[field].itemsize >= width:
        return ds
    dtype = np.dtype([(name, f"S{width}" if name == field else ds.dtype[name])
                      for name in ds.dtype.names])
    contents = ds[()].astype(dtype)
    attrs = dict(ds.attrs)
    del f[path]
    out = f.create_dataset(path, data=contents, compression="gzip", compression_opts=1)
    for key, value in attrs.items():
        out.attrs[key] = value
    return out


def modify(path, case):
    with h5py.File(path, "r+") as f:
        for mesh in f[NETWORKS].values():
            if isinstance(mesh, h5py.Group):
                mesh.attrs["Version"] = np.bytes_("1.0.18")
        if case == "beaver-shapes":
            ds = widen(f, CONDUITS, "Shape", 16)
            for index, (shape, span, rise) in BEAVER_SHAPES.items():
                row = ds[index]
                row["Shape"] = shape.encode()
                row["Span"] = span
                row["Rise"] = rise
                ds[index] = row


def inventory(path, prefix):
    result = {}
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset) and name.startswith(prefix):
                result[name] = (obj.shape, obj.dtype, obj[()].tobytes())
        f.visititems(visit)
    return result


def matching(first, second):
    return {key: key in first and key in second and first[key] == second[key]
            for key in sorted(first.keys() | second.keys())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Source project folder (left untouched)")
    parser.add_argument("geometry", help="Geometry HDF file name inside the project")
    parser.add_argument("rasmap", help="RAS Mapper file name inside the project")
    parser.add_argument("scratch", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("case")
    args = parser.parse_args()
    build_fixture(args.source, args.geometry, args.rasmap, args.scratch, args.fixtures, args.case)


def build_fixture(source, geometry, rasmap, scratch, fixtures, case, edit=None):
    """Run both native trials from fresh copies and record all pipe and pump datasets."""
    target = fixtures / case
    target.mkdir(parents=True, exist_ok=False)
    run_sets, statuses = [], []
    for trial in (1, 2):
        run = scratch / f"{case}-{trial}"
        shutil.copytree(source, run)
        geom = run / geometry
        modify(geom, case)
        if edit is not None:
            edit(geom, run / rasmap)
        if trial == 1:
            shutil.copyfile(geom, target / "input.hdf")
        result = RasProcess.compute_geometry(geom, run / rasmap, ras_version="7.0.2")
        log = result["stdout"] + "\n" + result["stderr"]
        failure_markers = ("geometry writer failed", "layer=error", "error(s) found with conduit")
        success = (result["success"] and "completed writing geometry" in log.lower()
                   and not any(marker in log.lower() for marker in failure_markers))
        (target / f"native-{trial}.log").write_text(log, encoding="utf-8")
        statuses.append(success)
        if success:
            run_sets.append((inventory(geom, "Geometry/Pipe "), inventory(geom, "Geometry/2D Flow Areas/"),
                                 inventory(geom, "Geometry/Pump Stations/")))
            if trial == 1:
                shutil.copyfile(geom, target / "native.hdf")
    receipt = {"source": str(source), "geometry": geometry, "native_success": statuses}
    if all(statuses):
        receipt["pipe_repeat"] = matching(run_sets[0][0], run_sets[1][0])
        receipt["pump_repeat"] = matching(run_sets[0][2], run_sets[1][2])
        receipt["pump_vs_input"] = matching(inventory(target / "input.hdf", "Geometry/Pump Stations/"),
                                             run_sets[0][2])
        receipt["2d_repeat"] = matching(run_sets[0][1], run_sets[1][1])
        receipt["2d_vs_input"] = matching(inventory(target / "input.hdf", "Geometry/2D Flow Areas/"),
                                          run_sets[0][1])
    (target / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    for file in target.iterdir():
        file.chmod(stat.S_IREAD)
    print(case, statuses, flush=True)


if __name__ == "__main__":
    main()
