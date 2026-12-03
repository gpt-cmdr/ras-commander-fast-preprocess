"""Every dataset a bundle shares with the native oracle, per area: rows/elements differing, max |d|, max ulp.
Also lists native per-area Stage 2 datasets the bundle lacks.  python fullcmp.py <oracle.hdf> <bundle> [--json out]"""
import json, sys
from pathlib import Path
import h5py, numpy as np
sys.path.insert(0, r"a local work folder")
from accept import compare, load_bundle, ulp, RAGGED, SCALARS
oracle, bundle = Path(sys.argv[1]), Path(sys.argv[2])
res = compare(oracle, bundle)
rb = load_bundle(bundle)
known = set(SCALARS) | {d for v in RAGGED.values() for d in v}
with h5py.File(oracle, "r") as f:
    for area in sorted({a for a, _ in rb}):
        g = f[f"Geometry/2D Flow Areas/{area}"]
        r = res.setdefault(area, {})
        for (a2, d), b in rb.items():
            if a2 != area or d in known or d not in g: continue
            a = g[d][()]
            if a.dtype.kind in "iu":
                b2 = np.asarray(b).astype(a.dtype).ravel(); a = a.ravel()
                neq = a != b2
                r[d] = {"elements": int(a.size), "differ": int(neq.sum()), "first": np.flatnonzero(neq)[:10].tolist()}
            else:
                a = np.asarray(a, np.float32).ravel(); b2 = np.asarray(b, np.float32).ravel()
                if a.shape != b2.shape: r[d] = {"status": "shape_mismatch", "native": a.shape, "rust": b2.shape}; continue
                neq = (a.view(np.uint32) != b2.view(np.uint32)) & ~(np.isnan(a) & np.isnan(b2))
                fin = neq & np.isfinite(a) & np.isfinite(b2)
                r[d] = {"elements": int(a.size), "differ": int(neq.sum()),
                        "max_abs": float(np.abs(a[fin] - b2[fin]).max()) if fin.any() else 0.0,
                        "max_ulp": int(ulp(a[neq], b2[neq]).max()) if neq.any() else 0, "first": np.flatnonzero(neq)[:10].tolist()}
        missing = []
        def visit(n, o):
            if isinstance(o, h5py.Dataset) and "/" in n and (area, n) not in rb: missing.append(n)
        g.visititems(visit)
        r["_native_not_in_bundle"] = missing
for area, r in res.items():
    print("==", area)
    for k, v in r.items():
        if k.startswith("_"): print(" ", k, v); continue
        if "rows_differ" in v: print(f"  {k}: {v['rows_differ']}/{v['rows']} rows differ (count {v['count_mismatch_rows']}), max_abs {v['max_abs_same_count']}, ulp {v['max_ulp_same_count']}, curve {v['max_curve_diff']}, first {v['first_rows'][:6]}")
        else: print(f"  {k}: {v.get('differ', v)}/{v.get('elements','')} max_abs {v.get('max_abs','-')} ulp {v.get('max_ulp','-')} first {v.get('first', [])[:6]}")
if "--json" in sys.argv: Path(sys.argv[sys.argv.index("--json") + 1]).write_text(json.dumps(res, indent=1))
