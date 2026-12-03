"""Dump one face's Stage 1 profile from a native oracle and a Rust stage1/all output (workstream M).

    python face_dump.py <oracle.hdf> <rust.hdf|bundle_dir> <face> [--area NAME]
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np


def area_group(f, name=None):
    g = f["Geometry/2D Flow Areas"]
    for k in g:
        if isinstance(g[k], h5py.Group) and (name is None or k == name):
            return g[k]
    raise KeyError(name)


def profile(path, face, name=None):
    p = Path(path)
    if p.is_dir():
        cands = list(p.glob("*.hdf"))
        p = cands[0]
    with h5py.File(p, "r") as f:
        try:
            a = area_group(f, name)
        except KeyError:
            a = f[list(f.keys())[0]]
            while "Faces Profile Info" not in a:
                a = a[list(a.keys())[0]]
        s, n = a["Faces Profile Info"][face]
        return a["Faces Profile Values"][s:s + n]


def main():
    o, r, face = sys.argv[1], sys.argv[2], int(sys.argv[3])
    name = sys.argv[sys.argv.index("--area") + 1] if "--area" in sys.argv else None
    po, pr = profile(o, face, name), profile(r, face, name)
    print(f"native {len(po)} points, rust {len(pr)} points")
    i = j = 0
    while i < len(po) or j < len(pr):
        a = po[i] if i < len(po) else None
        b = pr[j] if j < len(pr) else None
        if a is not None and b is not None and abs(a[0] - b[0]) < 1e-3:
            flag = "" if (a == b).all() else "  DIFF"
            print(f"{i:4d} {a[0]:14.6f} {a[1]:12.6f} | {j:4d} {b[0]:14.6f} {b[1]:12.6f}{flag}")
            i += 1
            j += 1
        elif b is None or (a is not None and a[0] < b[0]):
            print(f"{i:4d} {a[0]:14.6f} {a[1]:12.6f} |")
            i += 1
        else:
            print(f"     {'':14s} {'':12s} | {j:4d} {b[0]:14.6f} {b[1]:12.6f}")
            j += 1


if __name__ == "__main__":
    main()
