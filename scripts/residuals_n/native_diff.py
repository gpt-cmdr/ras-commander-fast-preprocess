"""Workstream N: element-wise differences between two native 7.0.1 geometry HDFs (repeat runs).

    python native_diff.py <reference.hdf> <run.hdf> [--watch-faces a,b] [--watch-cells a,b] [--json out]

Per area and computed dataset: the faces / cells / face points whose rows are not bitwise equal,
and whether each watched face or cell is equal.
"""
from __future__ import annotations

import json
import sys

import h5py
import numpy as np

RAGGED = {"Faces Profile": "faces", "Faces Area Elevation": "faces", "Cells Volume Elevation": "cells"}
SCALARS = {"FacePoints Elevation": "facepoints", "Faces Minimum Elevation": "faces",
           "Faces Low Elevation Centroid": "faces", "Cells Minimum Elevation": "cells",
           "Cells Surface Area": "cells", "Cells Center Manning's n": "cells"}


def ragged_rows(g, name):
    info, vals = g[name + " Info"][()], g[name + " Values"][()]
    return [vals[s:s + n].tobytes() for s, n in info[:, :2]]


def diff(a_path, b_path):
    out = {}
    with h5py.File(a_path, "r") as fa, h5py.File(b_path, "r") as fb:
        ga, gb = fa["Geometry/2D Flow Areas"], fb["Geometry/2D Flow Areas"]
        for area in ga:
            if not isinstance(ga[area], h5py.Group):
                continue
            A, B = ga[area], gb[area]
            r = {}
            for name in RAGGED:
                if name + " Info" not in A:
                    continue
                ra, rb = ragged_rows(A, name), ragged_rows(B, name)
                r[name] = [i for i, (x, y) in enumerate(zip(ra, rb)) if x != y] + (
                    ["count %d vs %d" % (len(ra), len(rb))] if len(ra) != len(rb) else [])
            for name in SCALARS:
                if name not in A:
                    continue
                x, y = A[name][()], B[name][()]
                if x.shape != y.shape:
                    r[name] = ["shape %s vs %s" % (x.shape, y.shape)]
                    continue
                xb = x.reshape(len(x), -1).view(np.uint8).reshape(len(x), -1)
                yb = y.reshape(len(y), -1).view(np.uint8).reshape(len(y), -1)
                r[name] = np.nonzero((xb != yb).any(axis=1))[0].tolist()
            out[area] = r
    return out


def main():
    a, b = sys.argv[1], sys.argv[2]
    wf = [int(v) for v in sys.argv[sys.argv.index("--watch-faces") + 1].split(",")] if "--watch-faces" in sys.argv else []
    wc = [int(v) for v in sys.argv[sys.argv.index("--watch-cells") + 1].split(",")] if "--watch-cells" in sys.argv else []
    d = diff(a, b)
    rep = {"reference": a, "run": b, "areas": {}}
    for area, r in d.items():
        bad_faces = sorted({i for k, v in r.items() if SCALARS.get(k, RAGGED.get(k)) == "faces" for i in v if isinstance(i, int)})
        bad_cells = sorted({i for k, v in r.items() if SCALARS.get(k, RAGGED.get(k)) == "cells" for i in v if isinstance(i, int)})
        rep["areas"][area] = {
            "per_dataset": {k: {"differ": len(v), "first": v[:20]} for k, v in r.items()},
            "faces_differing": bad_faces[:200], "faces_differing_count": len(bad_faces),
            "cells_differing": bad_cells[:200], "cells_differing_count": len(bad_cells),
            "watched_faces_equal": {f: f not in bad_faces for f in wf},
            "watched_cells_equal": {c: c not in bad_cells for c in wc},
        }
    s = json.dumps(rep, indent=1)
    if "--json" in sys.argv:
        open(sys.argv[sys.argv.index("--json") + 1], "w").write(s)
    print(s)


if __name__ == "__main__":
    main()
