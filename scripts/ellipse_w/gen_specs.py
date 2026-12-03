"""Workstream W: case specs of rotated ellipse modifications crossing Muncie g02 faces.

Writes ``specs/<case>.json`` for ``scripts/terrain_mods_l/mkcase.py`` (base ``muncie-t0``: Muncie
g02, face profile tolerance 0). Centres are chosen from the base oracle's mesh so that every
ellipse lies in densely meshed ground and features of one layer do not overlap, unless a case
wants overlap. Deterministic (no randomness).

- ``w_rot``: ten ellipses, rotations 30, 45, 90, -63.5, 150, 0.01, 0.033 (near-axis snap), 180,
  270 and 7.3 degrees, radii ratios 2 to 4, every elevation type;
- ``w_edge``: a near-tangent miss and a shallow graze of one face (1e-3 ft either side), a centre
  on a face midpoint, a centre on a face point, a ratio-10 sliver, an ellipse inside one cell,
  and angles 405 and -300;
- ``w_multi``: two overlapping layers of large rotated ellipses spanning many faces, plus a
  rotated circle (angle 60) and an unrotated ellipse.

    python gen_specs.py [out_dir]
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import h5py
import numpy as np

BASE = Path(r"a local work folder")
HERE = Path(__file__).resolve().parent


def mesh():
    with h5py.File(BASE, "r") as f:
        g = f["Geometry/2D Flow Areas/2D Interior Area"]
        return (g["Cells Center Coordinate"][()], g["FacePoints Coordinate"][()],
                g["Faces FacePoint Indexes"][()])


CELLS, FP, FI = mesh()


def dense(x, y, r):
    """Whether cell centres cover the disc of radius r + 100 about (x, y) (no mesh edge)."""
    rr = r + 100.0
    d = np.hypot(CELLS[:, 0] - x, CELLS[:, 1] - y)
    inside = (d < rr).sum()
    return inside >= 0.8 * math.pi * rr * rr / 2500.0


def pick_centres(radii, sep=60.0, start=0):
    """One centre per radius, far enough from each other, in dense mesh, scanning cells in a
    fixed stride order."""
    out = []
    order = np.lexsort((CELLS[:, 1], CELLS[:, 0]))[start::7]
    for r in radii:
        for k in order:
            x, y = CELLS[k]
            if not dense(x, y, r):
                continue
            if all(math.hypot(x - a, y - b) > r + rb + sep for a, b, rb in out):
                out.append((float(x), float(y), r))
                break
        else:
            raise SystemExit(f"no centre for radius {r}")
    return [(x, y) for x, y, _ in out]


def ell(x, y, rx, ry, angle, value, et):
    return {"x": x, "y": y, "rx": rx, "ry": ry, "angle": angle, "value": value, "et": et}


def support(rx, ry, angle_deg, nx, ny):
    """Half-width of the ellipse along unit normal (nx, ny)."""
    a = math.radians(angle_deg)
    # Ellipse axes: u along (cos a, sin a) with rx, v along (-sin a, cos a) with ry.
    pu = nx * math.cos(a) + ny * math.sin(a)
    pv = -nx * math.sin(a) + ny * math.cos(a)
    return math.hypot(rx * pu, ry * pv)


def face_near(x, y):
    """A face whose midpoint is nearest (x, y): its endpoints."""
    mids = (FP[FI[:, 0]] + FP[FI[:, 1]]) / 2
    k = int(np.argmin(np.hypot(mids[:, 0] - x, mids[:, 1] - y)))
    return FP[FI[k, 0]].astype(float), FP[FI[k, 1]].astype(float)


def offset_to_face(cx0, cy0, rx, ry, angle, gap):
    """A centre placing the ellipse `gap` ft beyond (gap > 0: outside, a miss) or inside
    (gap < 0, a graze) the line of the face nearest (cx0, cy0), on the face's midpoint normal."""
    a, b = face_near(cx0, cy0)
    d = b - a
    n = np.array([-d[1], d[0]]) / np.hypot(*d)
    h = support(rx, ry, angle, n[0], n[1])
    m = (a + b) / 2
    c = m + n * (h + gap)
    return float(c[0]), float(c[1])


def specs():
    ets = ["SetValue", "SetIfHigher", "SetIfLower", "Add"]
    # w_rot
    rot = [(30, 150, 60), (45, 120, 40), (90, 200, 50), (-63.5, 130, 75), (150, 90, 30),
           (0.01, 160, 80), (0.033, 140, 35), (180, 110, 55), (270, 180, 45), (7.3, 100, 25)]
    cs = pick_centres([r[1] for r in rot])
    feats = []
    for k, ((ang, rx, ry), (x, y)) in enumerate(zip(rot, cs)):
        # Off the regular 50 ft grid, so that faces are not crossed at round stations.
        x, y = x + 17.3127 - 3.1 * k, y - 8.6413 + 2.7 * k
        et = ets[k % 4]
        value = 1.25 if et == "Add" else {"rel": [-1.0, 0.75, -0.5][k % 3]}
        feats.append(ell(x, y, float(rx), float(ry), float(ang), value, et))
    w_rot = {"base": "muncie-t0", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
             "layers": [{"name": "ERot", "type": "Circle", "priority": 0, "features": feats}]}

    # w_edge
    cs = pick_centres([120, 120, 110, 110, 260, 30, 140, 140], start=3)
    e = []
    x, y = offset_to_face(*cs[0], 90.0, 30.0, 33.0, 1e-3)  # near-tangent miss
    e.append(ell(x, y, 90.0, 30.0, 33.0, {"rel": -1.0}, "SetValue"))
    x, y = offset_to_face(*cs[1], 90.0, 30.0, -21.0, -1e-3)  # shallow graze
    e.append(ell(x, y, 90.0, 30.0, -21.0, {"rel": -1.0}, "SetValue"))
    a, b = face_near(*cs[2])
    m = (a + b) / 2
    e.append(ell(float(m[0]), float(m[1]), 100.0, 40.0, 150.0, {"rel": 0.5}, "SetIfHigher"))  # centre on a face
    a, _ = face_near(*cs[3])
    e.append(ell(float(a[0]), float(a[1]), 95.0, 35.0, 62.0, {"rel": -0.75}, "SetIfLower"))  # centre on a face point
    e.append(ell(cs[4][0] + 6.25, cs[4][1] - 13.4, 250.0, 25.0, 12.5, {"rel": -1.5}, "SetValue"))  # ratio 10
    cc = CELLS[int(np.argmin(np.hypot(CELLS[:, 0] - cs[5][0], CELLS[:, 1] - cs[5][1])))]
    e.append(ell(float(cc[0]), float(cc[1]), 12.0, 5.0, 75.0, 2.0, "Add"))  # inside one cell
    e.append(ell(cs[6][0] - 9.87, cs[6][1] + 4.321, 130.0, 50.0, 405.0, {"rel": 0.25}, "SetValue"))
    e.append(ell(cs[7][0] + 21.5, cs[7][1] + 3.33, 125.0, 45.0, -300.0, {"rel": -0.25}, "SetValue"))
    w_edge = {"base": "muncie-t0", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
              "layers": [{"name": "EEdge", "type": "Circle", "priority": 0, "features": e}]}

    # w_multi
    cs = pick_centres([420, 300], sep=100.0, start=5)
    (x1, y1), (x2, y2) = cs
    x1, y1, x2, y2 = x1 + 11.731, y1 - 23.917, x2 - 7.0711, y2 + 19.6181
    a1 = [ell(x1, y1, 400.0, 150.0, 22.0, {"rel": -1.0}, "SetValue"),
          ell(x2, y2, 280.0, 90.0, 118.0, {"rel": 0.5}, "SetIfHigher"),
          ell(x1 + 150.0, y1 - 60.0, 90.0, 90.0, 60.0, {"rel": -2.0}, "SetValue")]  # rotated circle
    a2 = [ell(x1 - 120.0, y1 + 40.0, 300.0, 110.0, -15.0, {"rel": -0.5}, "SetIfLower"),
          ell(x2 + 60.0, y2 + 30.0, 150.0, 60.0, 0.0, 0.75, "Add")]  # unrotated ellipse
    w_multi = {"base": "muncie-t0", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
               "layers": [{"name": "EBig", "type": "Circle", "priority": 1, "features": a1},
                          {"name": "EOver", "type": "Circle", "priority": 0, "features": a2}]}
    return {"w_rot": w_rot, "w_edge": w_edge, "w_multi": w_multi}


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "specs"
    out.mkdir(parents=True, exist_ok=True)
    for k, v in specs().items():
        (out / f"{k}.json").write_text(json.dumps(v, indent=1))
        print(k, len(v["layers"]), [len(l["features"]) for l in v["layers"]])


if __name__ == "__main__":
    main()
