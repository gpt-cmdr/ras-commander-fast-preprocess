"""Acceptance comparison of a `ras-preprocess all --out` bundle with a native oracle (workstream L).

    python accept.py <oracle.hdf> <bundle_dir> [--json out.json]

Per area and dataset: elements/rows differing, max |Rust - native| and max ulp (float). For the
ragged tables (`Faces Profile`, `Faces Area Elevation`, `Cells Volume Elevation`) rows whose point
counts differ are compared as piecewise-linear curves: the max difference of the dependent
columns evaluated at the union of both rows' abscissae (elevation for the tables, station for
the profiles). The acceptance bar of the workstream is 0.01 ft (or the same in ft^2 / ft^3 where
noted, reported as is).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np

RAGGED = {
    "Faces Profile": ("Faces Profile Info", "Faces Profile Values"),
    "Faces Area Elevation": ("Faces Area Elevation Info", "Faces Area Elevation Values"),
    "Cells Volume Elevation": ("Cells Volume Elevation Info", "Cells Volume Elevation Values"),
}
SCALARS = ["FacePoints Elevation", "Faces Minimum Elevation", "Faces Low Elevation Centroid", "Cells Minimum Elevation",
           "Cells Surface Area", "Cells Center Manning's n"]


def ordered(b):
    b = b.astype(np.int64)
    return np.where(b < 0, np.int64(-2**31) - b, b)


def ulp(a, b):
    a = np.ascontiguousarray(a, dtype=np.float32)
    b = np.ascontiguousarray(b, dtype=np.float32)
    return np.abs(ordered(a.view(np.int32)) - ordered(b.view(np.int32)))


def load_bundle(bundle: Path):
    man = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    out = {}
    for e in man["datasets"]:
        out[(e["area"], e["dataset"])] = np.fromfile(bundle / e["file"], dtype=e["dtype"]).reshape(e["shape"])
    return out


def curve_diff(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Max |a - b| per dependent column, both curves evaluated at the union of abscissae."""
    xs = np.union1d(a[:, 0], b[:, 0])
    out = []
    for c in range(1, a.shape[1]):
        fa = np.interp(xs, a[:, 0], a[:, c])
        fb = np.interp(xs, b[:, 0], b[:, c])
        out.append(float(np.max(np.abs(fa - fb))) if len(xs) else 0.0)
    return np.array(out)


def compare(oracle: Path, bundle: Path) -> dict:
    rb = load_bundle(bundle)
    res = {}
    with h5py.File(oracle, "r") as f:
        areas = sorted({a for a, _ in rb})
        for area in areas:
            g = f[f"Geometry/2D Flow Areas/{area}"]
            r = {}
            for fam, (info, vals) in RAGGED.items():
                if (area, info) not in rb or info not in g:
                    continue
                ni, nv = g[info][()], g[vals][()].astype(np.float32)
                ri, rv = rb[(area, info)].reshape(-1, 2), rb[(area, vals)].reshape(len(rb[(area, vals)]), -1).astype(np.float32)
                nv = nv.reshape(len(nv), -1)
                rows = len(ni)
                diff_rows = count_rows = 0
                max_abs = np.zeros(nv.shape[1])
                max_ulp = 0
                curve_max = np.zeros(nv.shape[1] - 1)
                first = []
                for k in range(rows):
                    a = nv[ni[k, 0]:ni[k, 0] + ni[k, 1]]
                    b = rv[ri[k, 0]:ri[k, 0] + ri[k, 1]]
                    if a.shape == b.shape and a.tobytes() == b.tobytes():
                        continue
                    diff_rows += 1
                    if len(first) < 10:
                        first.append(k)
                    if a.shape == b.shape:
                        max_abs = np.maximum(max_abs, np.abs(a - b).max(axis=0))
                        max_ulp = max(max_ulp, int(ulp(a, b).max()))
                    else:
                        count_rows += 1
                    if len(a) and len(b):
                        curve_max = np.maximum(curve_max, curve_diff(a, b))
                r[fam] = {"rows": rows, "rows_differ": diff_rows, "count_mismatch_rows": count_rows,
                          "max_abs_same_count": [round(float(x), 7) for x in max_abs], "max_ulp_same_count": max_ulp,
                          "max_curve_diff": [round(float(x), 7) for x in curve_max], "first_rows": first}
            for d in SCALARS:
                if (area, d) not in rb or d not in g:
                    continue
                a = np.asarray(g[d][()], dtype=np.float32).ravel()
                b = np.asarray(rb[(area, d)], dtype=np.float32).ravel()
                if a.shape != b.shape:
                    r[d] = {"status": "shape_mismatch"}
                    continue
                both_nan = np.isnan(a) & np.isnan(b)
                neq = (a.view(np.uint32) != b.view(np.uint32)) & ~both_nan
                fin = neq & np.isfinite(a) & np.isfinite(b)
                r[d] = {"elements": int(a.size), "differ": int(neq.sum()),
                        "max_abs": float(np.abs(a[fin] - b[fin]).max()) if fin.any() else 0.0,
                        "max_ulp": int(ulp(a[neq], b[neq]).max()) if neq.any() else 0,
                        "first": np.flatnonzero(neq)[:10].tolist()}
            res[area] = r
    return res


if __name__ == "__main__":
    out = compare(Path(sys.argv[1]), Path(sys.argv[2]))
    if "--json" in sys.argv:
        Path(sys.argv[sys.argv.index("--json") + 1]).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1)[:6000])
