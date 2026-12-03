"""Per-dataset differing rows of a bundle vs a case oracle, each located at the nearest spec feature."""
import json, sys
from pathlib import Path
import h5py, numpy as np
sys.path.insert(0, r"a local work folder")
from accept import load_bundle, RAGGED, SCALARS
case = Path(r"a local work folder") / sys.argv[1]; bundle = Path(sys.argv[2])
spec = json.loads((case / "spec.json").read_text())
lines = [(li, fi, np.array(f.get("points") or f.get("ring"), float)) for li, l in enumerate(spec["layers"]) for fi, f in enumerate(l["features"])]
def nearest(p):
    best = None
    for li, fi, P in lines:
        for a, b in zip(P[:-1], P[1:]):
            d = b - a; t = np.clip((p - a) @ d / (d @ d), 0, 1); dd = np.hypot(*(p - a - t * d))
            if best is None or dd < best[0]: best = (round(float(dd), 1), fi)
    return best
rb = load_bundle(bundle); out = {}
with h5py.File(case / "src" / (spec["geom"] + ".oracle.hdf"), "r") as f:
    for area in sorted({a for a, _ in rb}):
        g = f[f"Geometry/2D Flow Areas/{area}"]
        fpc = g["FacePoints Coordinate"][()]; fpi = g["Faces FacePoint Indexes"][()]; cc = g["Cells Center Coordinate"][()]
        for fam, (info, vals) in RAGGED.items():
            if (area, info) not in rb or info not in g: continue
            ni, nv = g[info][()], g[vals][()].astype(np.float32).reshape(len(g[vals]), -1)
            ri = rb[(area, info)].reshape(-1, 2); rv = rb[(area, vals)].astype(np.float32).reshape(len(rb[(area, vals)]), -1)
            bad = [k for k in range(len(ni)) if nv[ni[k,0]:ni[k,0]+ni[k,1]].tobytes() != rv[ri[k,0]:ri[k,0]+ri[k,1]].tobytes()]
            loc = (lambda k: (fpc[fpi[k,0]] + fpc[fpi[k,1]]) / 2) if fam.startswith("Faces") else (lambda k: cc[k])
            out[fam] = [(k, nearest(loc(k))) for k in bad]
        for d in SCALARS:
            if (area, d) not in rb or d not in g: continue
            a = np.asarray(g[d][()], np.float32).ravel(); b = np.asarray(rb[(area, d)], np.float32).ravel()
            neq = (a.view(np.uint32) != b.view(np.uint32)) & ~(np.isnan(a) & np.isnan(b))
            loc = (lambda k: fpc[k]) if d.startswith("FacePoints") else ((lambda k: (fpc[fpi[k,0]] + fpc[fpi[k,1]]) / 2) if d.startswith("Faces") else (lambda k: cc[k]))
            out[d] = [(int(k), nearest(loc(k))) for k in np.flatnonzero(neq)]
for k, v in out.items():
    feats = sorted({x[1][1] for x in v})
    print(f"{k}: {len(v)} differ; features {feats}; {v[:12]}")
