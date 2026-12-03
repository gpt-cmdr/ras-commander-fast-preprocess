"""Which modification features do the faces that differ between two native HDFs cross?

    python locate_mods.py <case_spec.json> <a.hdf> <b.hdf> [--area "2D Interior Area"] [--json out]

For every face whose `Faces Profile` row differs (bytes) between a and b, lists the spec features
(workstream L case writer specs) whose polyline/ring the face segment intersects, with each
feature's layer, index, System Name, and whether it follows the first multi-member system of its
layer (the 7.0.1 "features after the first multi-member system are not obstructed" rule).
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
from shapely.geometry import LineString, Polygon


def face_rows(f, area):
    g = f[f"Geometry/2D Flow Areas/{area}"]
    info, vals = g["Faces Profile Info"][()], g["Faces Profile Values"][()]
    return g, info, vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--area", default="2D Interior Area")
    ap.add_argument("--json")
    x = ap.parse_args()
    spec = json.loads(Path(x.spec).read_text())
    with h5py.File(x.a, "r") as fa, h5py.File(x.b, "r") as fb:
        ga, ia, va = face_rows(fa, x.area)
        gb, ib, vb = face_rows(fb, x.area)
        fpc = ga["FacePoints Coordinate"][()]
        ffp = ga["Faces FacePoint Indexes"][()]
        diff = [k for k in range(len(ia))
                if va[ia[k, 0]:ia[k, 0] + ia[k, 1]].tobytes() != vb[ib[k, 0]:ib[k, 0] + ib[k, 1]].tobytes()]
    feats = []
    for L in spec["layers"]:
        seen: Counter = Counter(f.get("system") or "" for f in L["features"]) if L["type"] == "Levee" else Counter()
        first_multi = None
        for i, f in enumerate(L["features"]):
            s = f.get("system") or ""
            if L["type"] == "Levee" and s and seen[s] > 1 and first_multi is None:
                first_multi = i
        for i, f in enumerate(L["features"]):
            if "points" in f:
                geom = LineString(f["points"])
            elif "ring" in f:
                geom = Polygon(f["ring"]).exterior
            else:
                continue
            s = f.get("system") or ""
            feats.append({"layer": L["name"], "type": L["type"], "subtype": L.get("subtype"), "index": i,
                          "system": s, "members": seen.get(s, 0) if s else 0,
                          "after_first_multi_system": first_multi is not None and i > first_multi,
                          "is_first_multi_system": first_multi is not None and s == (L["features"][first_multi].get("system") or ""),
                          "geom": geom, "buffer": float(f.get("reach") or float(f.get("top", 0)) / 2 or 0.0) + 5.0})
    hits: Counter = Counter()
    per_face = {}
    for k in diff:
        seg = LineString(fpc[ffp[k]])
        near = [f for f in feats if seg.distance(f["geom"]) <= f["buffer"]]
        per_face[k] = [f"{f['layer']}[{f['index']}] sys={f['system']!r}" for f in near]
        for f in near:
            hits[(f["layer"], f["index"])] += 1
    summary = []
    for f in feats:
        summary.append({kk: f[kk] for kk in ("layer", "type", "subtype", "index", "system", "members",
                                             "after_first_multi_system", "is_first_multi_system")}
                       | {"differing_faces_near": hits.get((f["layer"], f["index"]), 0)})
    out = {"differing_faces": len(diff), "faces_without_feature": [k for k, v in per_face.items() if not v],
           "features": summary, "per_face": {str(k): v for k, v in list(per_face.items())[:200]}}
    if x.json:
        Path(x.json).write_text(json.dumps(out, indent=1))
    print(f"differing faces {len(diff)}; without nearby feature {len(out['faces_without_feature'])}")
    for s in summary:
        if s["type"] == "Levee" or s["differing_faces_near"]:
            print(f"  {s['layer']:8s}[{s['index']}] {s['type']}/{s['subtype']} sys={s['system']!r:6s} members={s['members']} "
                  f"after_first_multi={s['after_first_multi_system']!s:5s} first_multi={s['is_first_multi_system']!s:5s} "
                  f"faces={s['differing_faces_near']}")


if __name__ == "__main__":
    main()
