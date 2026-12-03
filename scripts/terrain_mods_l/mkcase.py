"""Workstream L driver: controlled terrain-modification cases with native HEC-RAS 7.0.1 oracles.

Layers are written directly into a copied `Terrain.hdf` in RAS Mapper's `/Modifications` layout
(the layout of the RAS Mapper-authored LWI, Scott AFB and Upper Guadalupe terrains), so forms the
ras-commander writer does not produce (control points, boundary elevations, rotated ellipses,
SetValue/Add ground lines, blank or shared System Names) can be tested. Every HEC-RAS action goes
through RAS Commander (`RasMap.recompute_property_tables`).

    python mkcase.py make <case> <spec.json>   copy a base project, write the layers
    python mkcase.py oracle <case>             native 7.0.1 Mapper recompute -> <g>.oracle.hdf
    python mkcase.py all <case> <spec.json>    make + oracle

Spec:
    {"base": "muncie" | "muncie-t0" | "be09", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
     "layers": [
       {"name": "P", "type": "Polygon", "priority": 2, "control_points": [[x, y, z], ...],
        "features": [{"ring": [[x, y], ...], "value": 940.0, "et": "SetValue", "gen": 0,
                      "tol": 20.0, "profile": [[s, z], ...]}]},
       {"name": "G", "type": "Levee", "subtype": "Channel", "priority": 0, "control_points": [...],
        "features": [{"points": [[x, y], ...], "profile": [[s, z], ...], "top": 10, "ls": 2,
                      "rs": 2, "reach": 40, "et": "SetIfLower", "tol": 50, "system": ""}]},
       {"name": "E", "type": "Circle", "priority": 1,
        "features": [{"x": .., "y": .., "rx": .., "ry": .., "angle": 0, "value": .., "et": ..}]}]}

A value may be {"rel": dz}: the median native cell minimum elevation within 150 ft of the
feature's centroid (unmodified base oracle) plus dz, rounded to 0.001.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

K_ROOT = Path(r"a local work folder")
# MKCASE_ROOT overrides the case root (workstream P wrote its cases to its own scratch).
ROOT = Path(os.environ.get("MKCASE_ROOT", r"a local work folder"))
# MKCASE_HECRAS_VERSION selects the native release (workstream W used 7.0.2).
VERSION = os.environ.get("MKCASE_HECRAS_VERSION", "7.0.1")


def case_dir(name: str) -> Path:
    return ROOT / "cases" / name


def log(name: str, msg: str) -> None:
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{name}] {msg}"
    print(line, flush=True)
    with (case_dir(name) / "log.txt").open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


class Local:
    """Local terrain elevations from the base oracle (cell minimum elevations)."""

    def __init__(self, base: str):
        p = K_ROOT / "base" / f"{base}.oracle.hdf"
        if not p.exists():
            p = K_ROOT / "base" / f"{base.split('-')[0]}.oracle.hdf"
        with h5py.File(p, "r") as f:
            g = f["Geometry/2D Flow Areas"]
            cs, zs = [], []
            for a in g:
                if isinstance(g[a], h5py.Group) and "Cells Minimum Elevation" in g[a]:
                    cs.append(g[a]["Cells Center Coordinate"][()])
                    zs.append(g[a]["Cells Minimum Elevation"][()])
        self.c = np.concatenate(cs)
        self.z = np.concatenate(zs)

    def at(self, x: float, y: float) -> float:
        d = np.hypot(self.c[:, 0] - x, self.c[:, 1] - y)
        sel = (d < 150) & np.isfinite(self.z)
        return float(np.median(self.z[sel])) if sel.any() else float(np.nanmedian(self.z))


def resolve(v, local: Local, xy) -> float:
    if isinstance(v, dict):
        return round(local.at(*xy) + float(v["rel"]), 3)
    return float(v)


def centroid(pts) -> tuple[float, float]:
    a = np.asarray(pts, float)
    return float(a[:, 0].mean()), float(a[:, 1].mean())


def create(g, name, data):
    """RasTerrainModWriter's storage (chunked, gzip). Native 7.0.1 ignores polygon and polyline
    layers whose datasets are contiguous (case x6), so this matters."""
    data = np.asarray(data)
    if data.size == 0:
        return g.create_dataset(name, data=data, maxshape=(None,) + data.shape[1:], chunks=(1,) + data.shape[1:] if data.ndim > 1 else (1,))
    return g.create_dataset(name, data=data, chunks=True, compression="gzip")


def col_attrs(ds, cols, row, ftype=None):
    ds.attrs["Column"] = np.array([c.encode() for c in cols])
    ds.attrs["Row"] = np.bytes_(row)
    if ftype:
        ds.attrs["Feature Type"] = np.bytes_(ftype)


def write_control_points(g, cps):
    cg = g.create_group("Control Points")
    cg.attrs["Type"] = np.bytes_("ElevationControlPointLayer")
    n = len(cps)
    at = np.zeros(n, dtype=[("Name", "S1"), ("Elevation", "<f4")])
    pts = np.zeros((n, 2), dtype="<f8")
    for i, (x, y, z) in enumerate(cps):
        at[i] = (b"", z)
        pts[i] = (x, y)
    create(cg, "Attributes", at)
    d = create(cg, "Points", pts)
    col_attrs(d, ["X", "Y"], "Points", "Point")


def write_polygon_layer(g, lay, local):
    feats = lay["features"]
    at = np.zeros(len(feats), dtype=[("Name", "S16"), ("Elevation Value", "<f4"), ("Elevation Type", "S11"),
                                     ("Elev Pt Tolerance", "<f4"), ("Generate Boundary Elevations", "u1"),
                                     ("Use ShapeFile Z Elevations", "u1")])
    info, parts, pts, pinfo, pvals = [], [], [], [], []
    for k, f in enumerate(feats):
        ring = [list(map(float, p)) for p in f["ring"]]
        if ring[0] != ring[-1]:
            ring.append(ring[0])
        c = centroid(ring)
        val = resolve(f.get("value", 0.0), local, c)
        at[k] = (f"Polygon {k + 1}".encode(), val, f.get("et", "SetValue").encode(), float(f.get("tol", 20.0)),
                 int(f.get("gen", 0)), 0)
        info.append([len(pts), len(ring), len(parts), 1])
        parts.append([0, len(ring)])
        pts.extend(ring)
        prof = [[float(s), resolve(z, local, c)] for s, z in f.get("profile", [])]
        pinfo.append([len(pvals), len(prof)])
        pvals.extend(prof)
    create(g, "Attributes", at)
    col_attrs(create(g, "Polygon Info", np.array(info, "<i4")),
              ["Point Starting Index", "Point Count", "Part Starting Index", "Part Count"], "Feature", "Polygon")
    col_attrs(create(g, "Polygon Parts", np.array(parts, "<i4")), ["Point Starting Index", "Point Count"], "Part")
    col_attrs(create(g, "Polygon Points", np.array(pts, "<f8")), ["X", "Y"], "Points")
    if lay.get("write_profiles", True):
        col_attrs(create(g, "Profile Info", np.array(pinfo, "<i4").reshape(-1, 2)), ["Starting Index", "Count"], "Feature")
        col_attrs(create(g, "Profile Values", np.array(pvals, "<f4").reshape(-1, 2)), ["X", "Y"], "Values")


def write_levee_layer(g, lay, local):
    feats = lay["features"]
    named = any(f.get("system") for f in feats) or lay.get("system_column", False)
    fields = ([("System Name", "S32")] if named else []) + [
        ("Name", "S16"), ("Elevation Type", "S11"), ("Top Elevation", "<f4"), ("Top Width", "<f4"),
        ("Left Slope", "<f4"), ("Right Slope", "<f4"), ("Max Reach", "<f4")] + (
        [("Transition Percent", "<f4")] if named else []) + [("Elev Pt Tolerance", "<f4")]
    at = np.zeros(len(feats), dtype=fields)
    info, parts, pts, pinfo, pvals = [], [], [], [], []
    for k, f in enumerate(feats):
        line = [list(map(float, p)) for p in f["points"]]
        c = centroid(line)
        row = []
        if named:
            row.append(f.get("system", "").encode())
        row += [f"Line {k + 1}".encode(), f.get("et", "SetIfLower").encode(), 0.0, float(f["top"]),
                float(f["ls"]), float(f["rs"]), float(f["reach"])]
        if named:
            row.append(float(f.get("transition", 0.0)))
        row.append(float(f.get("tol", 50.0)))
        at[k] = tuple(row)
        info.append([len(pts), len(line), len(parts), 1])
        parts.append([0, len(line)])
        pts.extend(line)
        prof = [[float(s), resolve(z, local, c)] for s, z in f.get("profile", [])]
        pinfo.append([len(pvals), len(prof)])
        pvals.extend(prof)
    create(g, "Attributes", at)
    col_attrs(create(g, "Polyline Info", np.array(info, "<i4")),
              ["Point Starting Index", "Point Count", "Part Starting Index", "Part Count"], "Feature", "Polyline")
    col_attrs(create(g, "Polyline Parts", np.array(parts, "<i4")), ["Point Starting Index", "Point Count"], "Part")
    col_attrs(create(g, "Polyline Points", np.array(pts, "<f8")), ["X", "Y"], "Points")
    col_attrs(create(g, "Profile Info", np.array(pinfo, "<i4").reshape(-1, 2)), ["Starting Index", "Count"], "Feature")
    col_attrs(create(g, "Profile Values", np.array(pvals, "<f4").reshape(-1, 2)), ["X", "Y"], "Values")


def write_circle_layer(g, lay, local):
    feats = lay["features"]
    at = np.zeros(len(feats), dtype=[("Name", "S1"), ("Elevation Value", "<f4"), ("Elevation Type", "S11")])
    rows = []
    for k, f in enumerate(feats):
        v = resolve(f["value"], local, (f["x"], f["y"]))
        at[k] = (b"", v, f.get("et", "SetValue").encode())
        rows.append([f["x"], f["y"], f["rx"], f["ry"], f.get("angle", 0.0)])
    create(g, "Attributes", at)
    d = create(g, "Circles", np.array(rows, "<f8"))
    d.attrs["Column Ordering"] = np.bytes_("X, Y, RadiusX, RadiusY, AngleRotation")


def make(name: str, spec_path: str) -> None:
    spec = json.loads(Path(spec_path).read_text())
    d = case_dir(name)
    if d.exists():
        raise SystemExit(f"{d} exists")
    shutil.copytree(K_ROOT / "base" / spec["base"], d / "src")
    (d / "spec.json").write_text(json.dumps(spec, indent=1))
    local = Local(spec["base"])
    terrain = d / "src" / spec["terrain"]
    with h5py.File(terrain, "a") as f:
        if "Modifications" in f:
            del f["Modifications"]
        root = f.create_group("Modifications")
        for lay in spec["layers"]:
            g = root.create_group(lay["name"])
            g.attrs["Type"] = np.bytes_(lay["type"])
            if lay.get("subtype"):
                g.attrs["Subtype"] = np.bytes_(lay["subtype"])
            g.attrs["Priority"] = np.int32(lay.get("priority", 0))
            if lay["type"] == "Polygon":
                write_polygon_layer(g, lay, local)
            elif lay["type"] == "Levee":
                write_levee_layer(g, lay, local)
            elif lay["type"] == "Circle":
                write_circle_layer(g, lay, local)
            else:
                raise SystemExit(f"unknown layer type {lay['type']}")
            if lay.get("control_points"):
                cps = [[x, y, resolve(z, local, (x, y))] for x, y, z in lay["control_points"]]
                write_control_points(g, cps)
            log(name, f"wrote {lay['type']} layer {lay['name']} ({len(lay['features'])} features)")


def oracle(name: str) -> None:
    from ras_commander import RasMap

    spec = json.loads((case_dir(name) / "spec.json").read_text())
    p = case_dir(name) / "src"
    g_text = p / spec["geom"]
    prj = next(p.glob("*.prj"))
    g_hdf = p / f"{spec['geom']}.hdf"
    shutil.copy2(K_ROOT / "base" / spec["base"] / f"{spec['geom']}.hdf", g_hdf)
    log(name, f"recompute_property_tables ({VERSION})")
    t0 = time.perf_counter()
    RasMap.recompute_property_tables(prj, g_text, hecras_version=VERSION)
    wall = time.perf_counter() - t0
    out = p / f"{spec['geom']}.oracle.hdf"
    shutil.copy2(g_hdf, out)
    with h5py.File(out, "r") as f:
        fv = f.attrs.get("File Version")
    log(name, f"oracle done {wall:.1f} s, File Version {fv!r}")
    rec = {"case": name, "wall_s": round(wall, 2), "file_version": str(fv),
           "sha256": hashlib.sha256(out.read_bytes()).hexdigest()}
    (case_dir(name) / "oracle.json").write_text(json.dumps(rec, indent=1))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "make":
        make(sys.argv[2], sys.argv[3])
    elif cmd == "oracle":
        oracle(sys.argv[2])
    elif cmd == "all":
        make(sys.argv[2], sys.argv[3])
        # The oracle runs in a fresh process: RasMapper shares hdf5.dll with h5py in-process, and
        # a recompute right after h5py wrote the terrain once ignored every modification (l1bt).
        import subprocess
        subprocess.run([sys.executable, __file__, "oracle", sys.argv[2]], check=True)
    else:
        raise SystemExit(__doc__)
