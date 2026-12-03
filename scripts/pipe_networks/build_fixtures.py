"""Run native 7.0.2 geometry completion twice on isolated Davis variants.

``--source`` names the Davis project to start from. Use the HEC-RAS 7.0.2 conversion written by
``convert_to_702.py``: the engine accepts pipe networks only in geometry labelled
``HEC-RAS 7.0.2 October 2026``. Without it, the stock 6.6 example is extracted.
"""
import argparse
import json
from pathlib import Path
import shutil
import stat

import h5py
import numpy as np

from ras_commander import RasExamples, RasProcess

NETWORKS = "Geometry/Pipe Networks"
CONDUITS = "Geometry/Pipe Conduits/Attributes"
NODES = "Geometry/Pipe Nodes/Attributes"
GEOMETRY = "DavisStormSystem.g02.hdf"
RASMAP = "DavisStormSystem.rasmap"
SHAPES = [
    (shape, span, rise)
    for shape in ("Circular", "Box", "Ellipse", "Arch", "Semi-Circle", "Low Arch", "High Arch")
    for span, rise in ((2, 1.25), (4.5, 3.75), (8, 8))
] + [("Conspan Arch", span, 3 + i % 4) for i, span in enumerate(
    (10, 11, 12, 14, 16, 24, 26, 28, 30, 32, 34, 36, 40, 42, 50)
)]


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


def modify(path, case, changes):
    with h5py.File(path, "r+") as f:
        for mesh in f[NETWORKS].values():
            if isinstance(mesh, h5py.Group):
                mesh.attrs["Version"] = np.bytes_("1.0.18")
        if changes:
            ds = widen(f, CONDUITS, "Shape", 16)
            for index, (shape, span, rise) in enumerate(changes):
                row = ds[index]
                for field, value in (("Shape", shape.encode()), ("Span", span), ("Rise", rise)):
                    row[field] = value
                ds[index] = row
        if case == "culvert-opening":
            ds = widen(f, NODES, "Node Type", 16)
            row = ds[4]
            row["Terrain Elevation Override"] = row["Invert Elevation"] + 0.01
            row["Node Type"] = b"Culvert Opening"
            ds[4] = row
        if case in {"junction-shift", "link-reuse"}:
            ds = widen(f, CONDUITS, "Shape", 16)
            row = ds[0]
            if case == "junction-shift":
                effective = float(row["US Elevation"] - row["DS Elevation"]) / float(row["Slope"])
                row["DS Offset"] += 0.25
                row["DS Elevation"] += 0.25
                row["Slope"] = float(row["US Elevation"] - row["DS Elevation"]) / effective
            else:
                row["Max Cell Length"] = 6.85
            ds[0] = row
        # Edit the individual numeric fields. A compound rewrite can truncate strings
        # occupying an entire fixed-width field, including the authored inlet name.
        if case == "terrain-stale":
            ds = f[NODES]
            junctions = np.flatnonzero(ds["Node Type"] == b"Junction")[:4]
            for key in ("Terrain Elevation", "Depth"):
                values = ds[key]
                values[junctions] += 0.25
                ds[key] = values
        if case == "derived-stale":
            ds = f[CONDUITS]
            for key, delta in (("DS Offset", 0.25), ("DS Elevation", 100), ("Slope", 0.125)):
                values = ds[key]
                values[0] += delta
                ds[key] = values
            ds = f[NODES]
            counts = ds["Total Connection Count"]
            counts[0] = 99
            ds["Total Connection Count"] = counts
        if case == "conduit-reroute":
            # Move every interior conduit vertex by a fixed offset. Endpoints stay on their
            # nodes, so connectivity is unchanged while the terrain profile paths, lengths
            # and offset polygons all move.
            info = f["Geometry/Pipe Conduits/Polyline Info"][()]
            points = f["Geometry/Pipe Conduits/Polyline Points"]
            values = points[()]
            for start, count, *_ in info:
                values[start + 1:start + count - 1] += (2.5, -1.5)
            points[...] = values
        if case == "wide-bend":
            ds = f[CONDUITS]
            spans = ds["Span"]
            spans[28] = 28.0
            ds["Span"] = spans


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
    parser.add_argument("scratch", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("--case", action="append", help="Build only the named cases")
    parser.add_argument("--run-prefix", default="")
    parser.add_argument("--source", type=Path, help="Converted Davis project folder")
    args = parser.parse_args()
    source = args.source or args.scratch / "source" / "Davis"
    if not source.is_dir():
        source = RasExamples.extract_project("Davis", source.parent)
    cases = {"davis": [], "shape-matrix": SHAPES, "junction-shift": [], "link-reuse": [],
             "culvert-opening": [], "pipe-arch": [("Pipe Arch", 4, 3)]}
    cases.update({f"conspan-{span}": [("Conspan Arch", span, 8)] for span in (13, 15, 17, 20)})
    selected = args.case or list(cases)
    cases.update(dict.fromkeys(("terrain-stale", "derived-stale", "wide-bend", "conduit-reroute"), []))
    for name in selected:
        target = args.fixtures / name
        target.mkdir(parents=True, exist_ok=False)
        run_sets = []
        statuses = []
        for trial in (1, 2):
            run = args.scratch / f"{args.run_prefix}{name}-{trial}"
            shutil.copytree(source, run)
            geom = run / GEOMETRY
            modify(geom, name, cases[name])
            if trial == 1:
                shutil.copyfile(geom, target / "input.hdf")
            result = RasProcess.compute_geometry(geom, run / RASMAP, ras_version="7.0.2")
            log = result["stdout"] + "\n" + result["stderr"]
            failure_markers = ("geometry writer failed", "layer=error", "error(s) found with conduit")
            success = (result["success"] and "completed writing geometry" in log.lower()
                       and not any(marker in log.lower() for marker in failure_markers))
            (target / f"native-{trial}.log").write_text(log, encoding="utf-8")
            statuses.append(success)
            if success:
                run_sets.append((inventory(geom, "Geometry/Pipe "), inventory(geom, "Geometry/2D Flow Areas/")))
                if trial == 1:
                    shutil.copyfile(geom, target / "native.hdf")
        receipt = {"native_success": statuses}
        if all(statuses):
            receipt["pipe_repeat"] = matching(run_sets[0][0], run_sets[1][0])
            receipt["2d_repeat"] = matching(run_sets[0][1], run_sets[1][1])
            receipt["2d_vs_input"] = matching(inventory(target / "input.hdf", "Geometry/2D Flow Areas/"),
                                              run_sets[0][1])
        (target / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for file in target.iterdir():
            file.chmod(stat.S_IREAD)
        print(name, statuses, flush=True)


if __name__ == "__main__":
    main()
