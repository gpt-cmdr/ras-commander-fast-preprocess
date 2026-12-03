"""Run with the repo mkcase.py: set MKCASE_ROOT=a local work folder, then
   python ../terrain_mods_l/mkcase.py all <case> <spec.json>"""
"""Quadtree-order probes: two synthetic start configurations plus F filler cps far from features."""
import json, sys, numpy as np
sys.path.insert(0, r"a local work folder")
from gen_specs import B
out, F, where = sys.argv[1], int(sys.argv[2]), sys.argv[3]  # where: before|after|split
def synth(b, order, dz0):
    cx, cy = B[b]; P = [[cx - 180.0, cy - 30.0], [cx + 120.0, cy + 30.0]]
    u = np.subtract(P[1], P[0]); L = float(np.hypot(*u)); u = u / L; n = np.array([-u[1], u[0]])
    base = np.array(P[0])
    c = [(base - dd * u + 2.0 * n).tolist() + [{"rel": dz0 + 0.25 * k}] for k, dd in enumerate((5, 15, 25, 35, 45))]
    if order == "desc": c = c[::-1]
    return {"points": P, "profile": [[0.0, {"rel": 1.0}], [L, {"rel": 1.0}]], "top": 10.0, "ls": 3.0, "rs": 3.0,
            "reach": 80.0, "et": "SetIfHigher", "tol": 50.0}, c
f1, c1 = synth(1, "asc", 1.0); f2, c2 = synth(6, "desc", 1.1)
rng = np.random.default_rng(7)
# fillers: in block 29 corner area, far (>100 ft) from both features
fx, fy = B[29]
fill = [[fx + float(rng.uniform(-200, 200)), fy + float(rng.uniform(-200, 200)), {"rel": 0.0}] for _ in range(F)]
if where == "before": cps = fill + c1 + c2
elif where == "after": cps = c1 + c2 + fill
else: cps = c1 + fill + c2
spec = {"base": "muncie-t0", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
        "layers": [{"name": "Lev", "type": "Levee", "subtype": "Levee", "priority": 5, "control_points": cps, "features": [f1, f2]}]}
json.dump(spec, open(out, "w"), indent=1)
