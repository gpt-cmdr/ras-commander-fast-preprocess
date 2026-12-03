"""q-probe with F fillers spread over +/- R ft around block 29 (after the candidates): separates the
control-point count from quadtree leaf splitting.  python gen_qspread.py out.json F R"""
import json, sys, numpy as np
sys.path.insert(0, r"a local work folder")
from gen_specs import B
out, F, R = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
def synth(b, order, dz0):
    cx, cy = B[b]; P = [[cx - 180.0, cy - 30.0], [cx + 120.0, cy + 30.0]]
    u = np.subtract(P[1], P[0]); L = float(np.hypot(*u)); u = u / L; n = np.array([-u[1], u[0]])
    base = np.array(P[0])
    c = [(base - dd * u + 2.0 * n).tolist() + [{"rel": dz0 + 0.25 * k}] for k, dd in enumerate((5, 15, 25, 35, 45))]
    if order == "desc": c = c[::-1]
    return {"points": P, "profile": [[0.0, {"rel": 1.0}], [L, {"rel": 1.0}]], "top": 10.0, "ls": 3.0, "rs": 3.0,
            "reach": 80.0, "et": "SetIfHigher", "tol": 50.0}, c
f1, c1 = synth(1, "asc", 1.0); f2, c2 = synth(6, "desc", 1.1)
rng = np.random.default_rng(7); fx, fy = B[29]
fill = [[fx + float(rng.uniform(-R, R)), fy + float(rng.uniform(-R, R)), {"rel": 0.0}] for _ in range(F)]
spec = {"base": "muncie-t0", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
        "layers": [{"name": "Lev", "type": "Levee", "subtype": "Levee", "priority": 5, "control_points": c1 + c2 + fill, "features": [f1, f2]}]}
json.dump(spec, open(out, "w"), indent=1)
