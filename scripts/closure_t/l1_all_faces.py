import h5py, numpy as np, sys, json
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT
A = h5py.File(r"a local work folder")["Geometry/2D Flow Areas/VE_VermilionRi"]
B = h5py.File(ORACLE_ROOT / "lwi-ve-g01" / "delivered" / "VE_VermilionRiver.g01.hdf", "r")["Geometry/2D Flow Areas/VE_VermilionRi"]
ia, ib = A["Faces Area Elevation Info"][:], B["Faces Area Elevation Info"][:]
va, vb = A["Faces Area Elevation Values"][:], B["Faces Area Elevation Values"][:]
pinfo = A["Faces Profile Info"][:]
n = len(ia); diff = []
for f in range(n):
    sa, na = ia[f]; sb, nb = ib[f]
    if na != nb or not np.array_equal(va[sa:sa+na].view(np.uint32), vb[sb:sb+nb].view(np.uint32)):
        diff.append(f)
diff = np.array(diff)
pp = pinfo[:, 1]
long_ = np.where(pp > 1000)[0]
print("faces", n, "differ modeller(6.4.1 delivered) vs 7.0.1 oracle:", len(diff))
print("long faces", len(long_), "of which differ:", int(np.isin(long_, diff).sum()))
for lo, hi in [(0, 100), (100, 300), (300, 600), (600, 1000), (1000, 99999)]:
    sel = (pp > lo) & (pp <= hi)
    print(f"  profile pts ({lo},{hi}]: faces {int(sel.sum())}, differ {int(np.isin(np.where(sel)[0], diff).sum())} ({100*np.isin(np.where(sel)[0], diff).sum()/max(sel.sum(),1):.3f}%)")
json.dump({"differ_count": int(len(diff)), "long_faces": long_.tolist(), "long_differ": [int(x) for x in long_ if x in set(diff.tolist())]}, open(sys.argv[1], "w"))
