"""Workstream O: controlled polygon layers of 48+ polygons whose boxes overlap, laid out so the
spatial-index order and the ID order disagree on faces and cells.

    python gen_overlap.py <out_dir>        write every spec (<case>.json) and print a summary

Every case is one polygon layer of n polygons. The spatial index then has
max(1, min(4096, round_half_even(n/32))) bins over the union of the polygon boxes.
Two tiny anchor polygons fix that union, so the bin boundaries fall where the pairs are:

- c2: n = 64, union aspect 3 -> 1 row x 2 columns (split at the union centre x);
- r2: n = 96, aspect 0.55 -> 2 rows x 1 column (split at the centre y; row 0 the top);
- c3: n = 96, aspect 4 -> 1 row x 3 columns;
- g4: n = 160, aspect 1 -> 2 x 2.

Along each bin boundary, groups of overlapping polygons are placed. In a "disagreeing" group the
lower ID lies wholly in the later bin and the higher ID reaches into the earlier bin, so a cell or
face spanning the boundary meets the higher ID first. Elevation types vary per group so the order
is visible: SetValue/SetValue, SetValue under SetIfHigher/SetIfLower (and the reverse), Add under
SetValue, SetIfHigher/SetIfHigher, a control group in ID order, and a triple. At the 2 x 2 centre,
a row-major / column-major discriminating pair is added. The remaining polygons are small
non-overlapping fillers on meshed ground; IDs are shuffled (fixed seed), keeping each group's
members in their required order.
"""
from __future__ import annotations

import json
import math
import random
import sys
from pathlib import Path

import h5py
import numpy as np

K_ROOT = Path(r"a local work folder")

BASES = {
    "muncie-t0": {"geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf", "oracle": "muncie.oracle.hdf", "cell": 50.0},
    "muncie": {"geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf", "oracle": "muncie.oracle.hdf", "cell": 50.0},
    "be09": {"geom": "BaldEagleDamBrk.g09", "terrain": "Terrain/Terrain50.hdf", "oracle": "be09.oracle.hdf", "cell": 250.0},
}

# name: (base, n, aspect, centre x, centre y, union height)
CASES = {
    "o_c2": ("muncie", 64, 3.0, 406730.0, 1803150.0, 2800.0),
    "o_c2t": ("muncie-t0", 64, 3.0, 406730.0, 1803150.0, 2800.0),
    "o_r2t": ("muncie-t0", 96, 0.55, 406700.0, 1803150.0, 5400.0),
    "o_c3t": ("muncie-t0", 96, 4.0, 406700.0, 1803150.0, 1500.0),
    "o_g4t": ("muncie-t0", 160, 1.0, 406730.0, 1803150.0, 3000.0),
    "o_g4t2": ("muncie-t0", 160, 1.0, 406760.0, 1803120.0, 3100.0),
    "o_be_c2": ("be09", 64, 3.0, 2041000.0, 344000.0, 9000.0),
    "o_be_r2": ("be09", 96, 0.55, 2041000.0, 344000.0, 16000.0),
}

SEEDS = {"o_g4t2": 11}

VARIANTS = [
    # (A et, A value, B et, B value); A is the lower ID.
    ("SetValue", -3.0, "SetValue", 2.5),
    ("SetValue", -2.0, "SetIfHigher", 1.5),
    ("SetValue", 2.0, "SetIfLower", -1.5),
    ("SetIfHigher", 1.5, "SetValue", -2.0),
    ("SetIfLower", -1.5, "SetValue", 2.0),
    ("Add", 2.0, "SetValue", -1.0),
    ("SetIfHigher", 1.0, "SetIfHigher", 2.0),
    ("SetIfLower", -1.0, "SetIfLower", -2.0),
]


def fit(count, minx, maxx, miny, maxy):
    """The native bin-raster sizing rule as RasterGrid::fit (no degenerate-extent branch needed here)."""
    w, h = maxx - minx, maxy - miny
    a = w / h
    if count <= 1:
        rows, cols = 1, 1
    else:
        s = math.sqrt(count / a)
        c, r = math.floor(s * a), math.floor(s)
        if r == 0:
            rows, cols = 1, count
        elif c == 0:
            rows, cols = count, 1
        else:
            rows, cols = r, c
    size = max(h / rows, w / cols) * 1.01
    cx, cy = minx + 0.5 * w, miny + 0.5 * h
    return rows, cols, size, cx - 0.5 * cols * size, cy + 0.5 * rows * size


def quad(x0, y0, x1, y1):
    """An irregular quadrilateral whose box is exactly [x0, x1] x [y0, y1]."""
    w, h = x1 - x0, y1 - y0
    return [[x0, y0 + 0.31 * h], [x0 + 0.62 * w, y0], [x1, y0 + 0.71 * h], [x0 + 0.37 * w, y1]]


def rnd(ring):
    return [[round(x, 3), round(y, 3)] for x, y in ring]


class Mesh:
    def __init__(self, base):
        with h5py.File(K_ROOT / "base" / BASES[base]["oracle"], "r") as f:
            g = f["Geometry/2D Flow Areas"]
            cs = [g[a]["Cells Center Coordinate"][()] for a in g if isinstance(g[a], h5py.Group) and "Cells Center Coordinate" in g[a]]
        self.c = np.concatenate(cs)
        self.cell = BASES[base]["cell"]

    def meshed(self, x0, y0, x1, y1):
        step = self.cell
        xs = np.arange(x0, x1 + step, step)
        ys = np.arange(y0, y1 + step, step)
        for x in xs:
            for y in ys:
                if np.min(np.hypot(self.c[:, 0] - x, self.c[:, 1] - y)) > 0.9 * self.cell:
                    return False
        return True


def boxes_overlap(a, b, pad=0.0):
    return not (a[0] > b[2] + pad or a[2] < b[0] - pad or a[1] > b[3] + pad or a[3] < b[1] - pad)


def make(name):
    base, n, aspect, cx, cy, dy = CASES[name]
    mesh = Mesh(base)
    c = BASES[base]["cell"]
    k = c / 50.0
    dx = aspect * dy
    ux0, ux1, uy0, uy1 = cx - dx / 2, cx + dx / 2, cy - dy / 2, cy + dy / 2
    want = max(1, min(4096, round(n / 32)))  # Python round is half-to-even
    rows, cols, size, gminx, gmaxy = fit(want, ux0, ux1, uy0, uy1)
    xb = [gminx + size * j for j in range(1, cols)]  # column boundaries (earlier bin to the left)
    yb = [gmaxy - size * i for i in range(1, rows)]  # row boundaries (earlier bin above)
    groups = []  # each: list of features in required ID order
    used = []  # boxes taken

    def free(b, pad):
        return all(not boxes_overlap(b, u, pad) for u in used)

    def place(boundary_kind, at, lo, hi):
        """Groups along one boundary: 'x' (vertical line x = at, earlier = left) or 'y'."""
        span_v = 4.2 * 50 * k
        v = lo + span_v / 2 + 20 * k
        vi = 0
        while v + span_v / 2 < hi:
            def world(u0, u1, v0, v1):
                if boundary_kind == "x":
                    return (at + u0, v + v0, at + u1, v + v1)
                return (v + v0, at - u1, v + v1, at - u0)
            A = world(2 * k, 140 * k, -80 * k, 80 * k)
            B = world(-140 * k, 70 * k, -60 * k, 100 * k)
            tot = (min(A[0], B[0]), min(A[1], B[1]), max(A[2], B[2]), max(A[3], B[3]))
            if mesh.meshed(*tot) and free(tot, 60 * k):
                kind = vi % (len(VARIANTS) + 2)
                if kind < len(VARIANTS):
                    ea, va, eb, vb = VARIANTS[kind]
                    groups.append([(A, ea, va), (B, eb, vb)])
                elif kind == len(VARIANTS):
                    # Control: the lower ID straddles, the higher lies in the later bin only.
                    groups.append([(B, "SetValue", -2.5), (A, "SetValue", 3.0)])
                else:
                    C = world(-110 * k, 40 * k, -100 * k, 20 * k)
                    groups.append([(A, "SetValue", -3.0), (B, "SetValue", 2.0), (C, "SetIfHigher", 3.5)])
                used.append(tot)
                vi += 1
                v += span_v + 70 * k
            else:
                v += 50 * k

    for x in xb:
        place("x", x, uy0, uy1)
    for y in yb:
        place("y", y, ux0, ux1)
    if rows == 2 and cols == 2:
        bx, by = xb[0], yb[0]
        # Row-major meets the top-right bin before the bottom-left one; column-major the reverse.
        right = (bx + 3 * k, by - 120 * k, bx + 120 * k, by + 120 * k)  # TR + BR
        bottom = (bx - 120 * k, by - 120 * k, bx + 120 * k, by - 3 * k)  # BL + BR
        for b in (right, bottom):
            used.append(b)
        groups.append([(bottom, "SetValue", -3.0), (right, "SetValue", 2.5)])
    anchors = [[(ux0, uy0, ux0 + 0.2 * c, uy0 + 0.2 * c), "SetValue", 0.0], [(ux1 - 0.2 * c, uy1 - 0.2 * c, ux1, uy1), "SetValue", 0.0]]
    nfixed = sum(len(g) for g in groups) + 2
    if nfixed > n:
        raise SystemExit(f"{name}: {nfixed} group features exceed n = {n}")
    # Fillers on meshed ground, away from the groups and each other.
    rng = random.Random(SEEDS.get(name, 7))
    fillers = []
    tries = 0
    ets = ["SetValue", "SetIfHigher", "SetIfLower", "Add"]
    while len(fillers) < n - nfixed:
        tries += 1
        if tries > 200000:
            raise SystemExit(f"{name}: could not place fillers ({len(fillers)})")
        x = rng.uniform(ux0 + 2 * c, ux1 - 2 * c)
        y = rng.uniform(uy0 + 2 * c, uy1 - 2 * c)
        s = rng.uniform(0.5, 1.2) * c
        b = (x - s / 2, y - s / 2, x + s / 2, y + s / 2)
        if not free(b, 1.5 * c) or not mesh.meshed(*b):
            continue
        used.append(b)
        et = ets[len(fillers) % 4]
        fillers.append([(b, et, 1.0 if et == "Add" else rng.choice([-1.5, -0.5, 0.75, 1.25]))])
    items = groups + fillers + [[a] for a in anchors]
    tokens = [gi for gi, g in enumerate(items) for _ in g]
    rng.shuffle(tokens)
    nxt = [0] * len(items)
    feats = []
    for gi in tokens:
        b, et, val = items[gi][nxt[gi]]
        nxt[gi] += 1
        value = val if et == "Add" else {"rel": val}
        feats.append({"ring": rnd(quad(*b)), "value": value, "et": et, "group": gi if len(items[gi]) > 1 else None})
    for f in feats:
        f.pop("group")
    spec = {"base": base, "geom": BASES[base]["geom"], "terrain": BASES[base]["terrain"],
            "layers": [{"name": "Over", "type": "Polygon", "priority": 0, "features": feats}],
            "layout": {"n": n, "bins": want, "rows": rows, "cols": cols, "cell": size, "x_boundaries": xb,
                       "y_boundaries": yb, "groups": len(groups), "fillers": len(fillers)}}
    return spec


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    only = sys.argv[2].split(",") if len(sys.argv) > 2 else list(CASES)
    for name in only:
        spec = make(name)
        (out / f"{name}.json").write_text(json.dumps(spec, indent=1))
        print(name, spec["layout"])


if __name__ == "__main__":
    main()
