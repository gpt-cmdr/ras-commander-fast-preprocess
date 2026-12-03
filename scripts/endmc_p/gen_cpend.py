"""Run with the repo mkcase.py: set MKCASE_ROOT=a local work folder, then
   python ../terrain_mods_l/mkcase.py all <case> <spec.json>"""
"""Workstream P: levee control points at feature ends (ELC faces 28470, 49594)."""
import json, sys, h5py, numpy as np
sys.path.insert(0, r"a local work folder")
from gen_specs import block, B
T = r"a local work folder"
with h5py.File(T, "r") as f:
    g = f["Modifications/Levee Elevation"]
    at = g["Attributes"][:]; inf = g["Polyline Info"][:]; pts = g["Polyline Points"][:]
    cpp = g["Control Points/Points"][:]; cpa = g["Control Points/Attributes"][:]
def line(i): s, c = inf[i][0], inf[i][1]; return pts[s:s+c]
def clip(P, centre, R):
    """vertices of P within R of centre (a contiguous run)."""
    d = np.hypot(*(P - centre).T); k = np.nonzero(d <= R)[0]
    return P[k.min():k.max()+1]
def rep(feats, centre, R, cpR, bc, zref, dz0):
    """features (index, keep-run) and cps near centre, translated so centre -> block centre bc."""
    out_f, ids = [], []
    for i in feats:
        P = clip(line(i), centre, R); a = at[i]
        out_f.append({"points": (P - centre + bc).round(4).tolist(), "profile": [[0.0, {"rel": dz0}], [float(np.hypot(*np.diff(P,axis=0).T).sum()), {"rel": dz0}]],
                      "top": float(a["Top Width"]), "ls": float(a["Left Slope"]), "rs": float(a["Right Slope"]), "reach": float(a["Max Reach"]),
                      "et": a["Elevation Type"].decode(), "tol": float(a["Elev Pt Tolerance"])})
    d = np.hypot(*(cpp - centre).T); sel = np.nonzero(d <= cpR)[0]
    cps = [[*(cpp[k] - centre + bc).round(4).tolist(), {"rel": round(float(cpa[k]["Elevation"]) - zref + dz0, 3)}] for k in sel]
    return out_f, cps, sel.tolist()
feats, cps, meta = [], [], {}
# A: junction of features 12 (end) and 11 (start)
J = line(11)[0]
f, c, ids = rep([12, 11], J, 200.0, 230.0, np.array(B[20]), 19.84, 2.0); feats += f; cps += c; meta["A"] = ids
# B: end of feature 5
E5 = line(5)[-1]
f, c, ids = rep([5], E5, 200.0, 230.0, np.array(B[21]), 15.37, 2.0); feats += f; cps += c; meta["B"] = ids
# Synthetic: straight levee W->E through a block; cps beyond the end at 5..45 ft (ascending or descending IDs).
def synth(b, reach, tol, order, dists=(5, 15, 25, 35, 45), lat=2.0, end="end"):
    cx, cy = B[b]; P = [[cx - 180.0, cy - 30.0], [cx + 120.0, cy + 30.0]]
    u = np.subtract(P[1], P[0]); L = float(np.hypot(*u)); u = u / L; n = np.array([-u[1], u[0]])
    base = np.array(P[1] if end == "end" else P[0]); sgn = 1 if end == "end" else -1
    pts_ = [(base + sgn * dd * u + lat * n).tolist() + [{"rel": 1.0 + 0.25 * k}] for k, dd in enumerate(dists)]
    if order == "desc": pts_ = pts_[::-1]
    # one interior point too
    mid = (np.array(P[0]) + 150.0 * u + 1.0 * n).tolist() + [{"rel": 1.5}]
    return {"points": P, "profile": [[0.0, {"rel": 1.0}], [L, {"rel": 1.0}]], "top": 10.0, "ls": 3.0, "rs": 3.0,
            "reach": reach, "et": "SetIfHigher", "tol": tol}, [mid] + pts_
for b, reach, tol, order, end in [(1, 80, 50, "asc", "end"), (2, 80, 50, "desc", "end"), (3, 100, 50, "asc", "end"),
                                   (4, 40, 50, "asc", "end"), (5, 80, 30, "asc", "end"), (6, 80, 50, "asc", "start"),
                                   (7, 80, 50, "desc", "start"), (8, 60, 50, "asc", "end")]:
    f1, c1 = synth(b, reach, tol, order, end=end); feats.append(f1); cps += c1
spec = {"base": "muncie-t0", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
        "layers": [{"name": "Levee Elevation", "type": "Levee", "subtype": "Levee", "priority": 5, "control_points": cps, "features": feats}],
        "meta": meta}
json.dump(spec, open(sys.argv[1], "w"), indent=1)
print(len(feats), "features", len(cps), "cps", {k: len(v) for k, v in meta.items()})
