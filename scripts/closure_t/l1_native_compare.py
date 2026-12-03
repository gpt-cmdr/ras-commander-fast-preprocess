"""Workstream T, L-1: compare the 8 Vermilion long faces (>1000 profile points) across native runs."""
import h5py, numpy as np, json, sys
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT
LONG = [47150, 224889, 233562, 241568, 244975, 245563, 246105, 246133]
files = {
 "oracleA_701": r"a local work folder",
 "org_g09": r"a local work folder",
 "modeller_g01_delivered": str(ORACLE_ROOT / "lwi-ve-g01" / "delivered" / "VE_VermilionRiver.g01.hdf"),
}
def rows(path):
    f = h5py.File(path, "r")
    a = f["Geometry/2D Flow Areas/VE_VermilionRi"]
    info = a["Faces Area Elevation Info"][:]; vals = a["Faces Area Elevation Values"]
    pinfo = a["Faces Profile Info"][:] if "Faces Profile Info" in a else None
    out = {}
    for fc in LONG:
        s, n = info[fc]; out[fc] = (vals[s:s+n], None if pinfo is None else int(pinfo[fc][1]))
    lec = a["Faces Low Elevation Centroid"][:] if "Faces Low Elevation Centroid" in a else None
    return f.attrs.get("File Version"), out, info, lec
R = {k: rows(p) for k, p in files.items()}
for k, v in R.items(): print(k, v[0])
base = "oracleA_701"
res = {}
for k in files:
    if k == base: continue
    same_info = np.array_equal(R[k][2], R[base][2])
    print(f"\n{k} vs {base}: Faces Area Elevation Info identical: {same_info}")
    for fc in LONG:
        a, pa = R[base][1][fc]; b, pb = R[k][1][fc]
        eq = a.shape == b.shape and np.array_equal(a.view(np.uint32), b.view(np.uint32))
        d = float(np.max(np.abs(a - b))) if a.shape == b.shape else None
        print(f"  face {fc}: profile pts {pa}/{pb} rows {a.shape[0]}/{b.shape[0]} bitwise {eq} max|d| {d}")
        res.setdefault(k, {})[fc] = {"bitwise": bool(eq), "max_abs": d, "rows": [int(a.shape[0]), int(b.shape[0])]}
    # how many faces overall differ (same row layout only)
    if same_info:
        va = h5py.File(files[base])["Geometry/2D Flow Areas/VE_VermilionRi/Faces Area Elevation Values"][:]
        vb = h5py.File(files[k])["Geometry/2D Flow Areas/VE_VermilionRi/Faces Area Elevation Values"][:]
        diff_rows = np.where(np.any(va.view(np.uint32) != vb.view(np.uint32), axis=1))[0]
        info = R[base][2]; starts = info[:, 0]
        faces = sorted(set(np.searchsorted(starts, diff_rows, side="right") - 1))
        print("  faces differing overall:", len(faces), faces[:20])
        res[k]["faces_differing_overall"] = [int(x) for x in faces]
json.dump(res, open(sys.argv[1], "w"), indent=1)
