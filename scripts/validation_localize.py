"""Localize Rust-vs-native mismatches of one geometry (workstream J).

Reads a native oracle geometry HDF and a Rust ``ras-preprocess all --out`` bundle of it, finds every
mismatched face (Stage 1 profile, Stage 3 face table) and cell (Stage 4 volume curve, minimum
elevation), and reports where they are. With ``--terrain``, it also measures the distance from
each element to the nearest vector feature of the terrain's root ``/Modifications`` group
(polylines, polygons, circles; control points as points) and compares that with the distance
distribution over all elements, which tells whether the mismatches follow the modifications.

    python scripts/validation_localize.py <oracle g.hdf> <bundle dir> [--terrain T.hdf] [--json out.json]

Read-only; no HEC-RAS process is started.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import numpy as np


def bundle_arrays(bundle: Path) -> dict:
    man = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    out: dict = {}
    for e in man["datasets"]:
        out.setdefault(e["area"], {})[e["dataset"]] = np.fromfile(bundle / e["file"], dtype=e["dtype"]).reshape(e["shape"])
    return out


def packed_rows_differ(ri, rv, ni, nv) -> np.ndarray:
    """Per element of a packed Info/Values pair: True where count or any value bit differs."""
    n = len(ri)
    bad = (ri[:, 1] != ni[:, 1])
    rvb = rv.view(np.uint32).reshape(len(rv), -1)
    nvb = np.ascontiguousarray(nv).view(np.uint32).reshape(len(nv), -1)
    for i in np.flatnonzero(~bad):
        s, c = ri[i]
        t = ni[i, 0]
        if c and not np.array_equal(rvb[s:s + c], nvb[t:t + c]):
            bad[i] = True
    return bad[:n]


def modification_features(terrain: Path) -> list[dict]:
    from shapely.geometry import LineString, Point, Polygon

    feats: list[dict] = []
    with h5py.File(terrain, "r") as f:
        m = f.get("Modifications")
        if m is None:
            return feats

        def layer(name, g):
            if not isinstance(g, h5py.Group):
                return
            for kind in ("Polyline", "Polygon"):
                if f"{kind} Info" in g and f"{kind} Points" in g:
                    info = g[f"{kind} Info"][()]
                    pts = g[f"{kind} Points"][()][:, :2]
                    for k, row in enumerate(info):
                        s, c = int(row[0]), int(row[1])
                        xy = pts[s:s + c]
                        if len(xy) >= 3 and kind == "Polygon":
                            geom = Polygon(xy).buffer(0)
                        elif len(xy) >= 2:
                            geom = LineString(xy)
                        else:
                            geom = Point(xy[0])
                        feats.append({"layer": name, "kind": kind, "index": k, "geom": geom})
            if "Circles" in g:
                for k, row in enumerate(g["Circles"][()]):
                    feats.append({"layer": name, "kind": "Circle", "index": k,
                                  "geom": Point(row[0], row[1]).buffer(float(row[2]) if len(row) > 2 else 0.0)})
            if "Points" in g and "Info" not in g:
                for k, row in enumerate(g["Points"][()]):
                    feats.append({"layer": name, "kind": "Point", "index": k, "geom": Point(row[0], row[1])})

        m.visititems(layer)
    return feats


def distances(xy: np.ndarray, feats: list[dict]) -> np.ndarray:
    from shapely import STRtree, points

    if not feats:
        return np.full(len(xy), np.inf)
    tree = STRtree([f["geom"] for f in feats])
    pts = points(xy)
    _, d = tree.query_nearest(pts, return_distance=True, all_matches=False)
    return np.asarray(d)


def describe(d: np.ndarray) -> dict:
    if d.size == 0:
        return {"n": 0}
    q = np.percentile(d, [50, 90, 99, 100])
    return {"n": int(d.size), "p50": float(q[0]), "p90": float(q[1]), "p99": float(q[2]), "max": float(q[3])}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("oracle", type=Path)
    ap.add_argument("bundle", type=Path)
    ap.add_argument("--terrain", type=Path)
    ap.add_argument("--json", type=Path)
    args = ap.parse_args()
    rust = bundle_arrays(args.bundle)
    feats = modification_features(args.terrain) if args.terrain else []
    report: dict = {"oracle": str(args.oracle), "bundle": str(args.bundle),
                    "modification_features": len(feats),
                    "modification_layers": sorted({f["layer"] for f in feats}), "areas": {}}
    with h5py.File(args.oracle, "r") as f:
        for area, r in rust.items():
            g = f[f"Geometry/2D Flow Areas/{area}"]
            fp = g["FacePoints Coordinate"][()]
            fpi = g["Faces FacePoint Indexes"][()]
            face_xy = (fp[fpi[:, 0]] + fp[fpi[:, 1]]) / 2
            cell_xy = g["Cells Center Coordinate"][()]
            if "Faces Profile Info" in g:  # 6.x geometry HDFs store no face profiles
                s1 = packed_rows_differ(r["Faces Profile Info"], r["Faces Profile Values"],
                                        g["Faces Profile Info"][()], g["Faces Profile Values"][()])
            else:
                s1 = np.zeros(len(r["Faces Profile Info"]), dtype=bool)
            s3 = packed_rows_differ(r["Faces Area Elevation Info"], r["Faces Area Elevation Values"],
                                    g["Faces Area Elevation Info"][()], g["Faces Area Elevation Values"][()])
            s4 = packed_rows_differ(r["Cells Volume Elevation Info"], r["Cells Volume Elevation Values"],
                                    g["Cells Volume Elevation Info"][()], g["Cells Volume Elevation Values"][()])
            s4 |= r["Cells Minimum Elevation"].view(np.uint32) != g["Cells Minimum Elevation"][()].view(np.uint32)
            cell_n = r["Cells Center Manning's n"].view(np.uint32) != g["Cells Center Manning's n"][()].view(np.uint32)
            a: dict = {"faces": int(len(s1)), "cells": int(len(s4)),
                       "s1_faces_differ": int(s1.sum()), "s3_faces_differ": int(s3.sum()),
                       "s3_differ_not_s1": int((s3 & ~s1).sum()), "s4_cells_differ": int(s4.sum()),
                       "s2_cell_n_differ": int(cell_n.sum()),
                       "s1_first": np.flatnonzero(s1)[:20].tolist(), "s4_first": np.flatnonzero(s4)[:20].tolist()}
            if s4.any():
                rv = r["Cells Minimum Elevation"]
                nv = g["Cells Minimum Elevation"][()]
                dz = (rv - nv)[s4]
                dz = dz[np.isfinite(dz)]
                a["s4_min_elev_diff"] = describe(np.abs(dz))
            if feats:
                df = distances(face_xy, feats)
                dc = distances(cell_xy, feats)
                a["face_distance_all"] = describe(df)
                a["face_distance_s1_differ"] = describe(df[s1])
                a["cell_distance_all"] = describe(dc)
                a["cell_distance_s4_differ"] = describe(dc[s4])
                a["s4_differ_within_100"] = int((dc[s4] <= 100).sum())
                a["cells_within_100"] = int((dc <= 100).sum())
            report["areas"][area] = a
    text = json.dumps(report, indent=2)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
