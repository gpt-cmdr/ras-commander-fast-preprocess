"""Compare clean-mask Composite LC values with native HEC-RAS 7.0.1 outputs (defect D-4).

The clean-mask arrays (raw little-endian f32/i32, real cells) were dumped from the Rust engine
with `Stage2Options::default()` (`CompositeMask::Fresh`) on the be701-clc run1 HDF by a temporary
test calling `compute_stage2`. Paths below are the 2026-11-23 workspace, archived (read only) under
a local work folder on 2026-11-28 from a local work folder
Writes evidence/d4-clean-mask-vs-native-clc-701.json (run from the repository root).
"""
import json, sys
import numpy as np, h5py
from pathlib import Path
clean = Path(r"a local work folder")
runs = {"native_limit_1_4": r"a local work folder",
        "native_limit_8": r"a local work folder"}
G = "Geometry/2D Flow Areas/BaldEagleCr"
out = {"description": "Clean-mask (each cell starts from an empty pixel mask) composite values, computed by an independent reimplementation that reproduces native 7.0.1 bitwise when the native mask rule is applied, compared with native HEC-RAS 7.0.1 outputs. Real cells only.", "chunk": 4000, "comparisons": {}}
for label, path in runs.items():
    res = {}
    with h5py.File(path, "r") as f:
        nreal = f[G + "/Infiltration/Cell Center Classifications"].shape[0]
        pairs = {"Cells Center Manning's n": (np.fromfile(clean/"cell_n.f32", "<f4")[:nreal], f[G+"/Cells Center Manning's n"][:nreal])}
        for p in clean.glob("*__*"):
            fam, name = p.stem.split("__")
            dt = "<i4" if p.suffix == ".i32" else "<f4"
            pairs[f"{fam}/{name}"] = (np.fromfile(p, dt), f[f"{G}/{fam}/{name}"][()])
    for k, (c, n) in pairs.items():
        same = (c.view(np.uint32) == n.view(np.uint32)) if c.dtype.kind == "f" else (c == n)
        idx = np.flatnonzero(~same)
        r = {"real_cells": int(c.size), "differing": int(idx.size), "differing_pct": round(100*idx.size/c.size, 2),
             "first_indices": idx[:8].tolist(),
             "differing_by_4000_cell_chunk": np.bincount(idx//4000, minlength=5).tolist(),
             "chunk_start_cells_differing": [int(i) for i in idx if i % 4000 == 0]}
        if c.dtype.kind == "f" and idx.size:
            d = np.abs(c[idx].astype(float) - n[idx].astype(float)); base = np.abs(n[idx].astype(float))
            nz = base > 0
            r["max_abs_diff"] = float(d.max()); r["max_rel_diff_vs_native"] = float((d[nz]/base[nz]).max()) if nz.any() else None
            r["median_abs_diff_of_differing"] = float(np.median(d))
            j = idx[np.argmax(d)]; r["max_abs_at_cell"] = int(j); r["max_abs_values_clean_vs_native"] = [float(c[j]), float(n[j])]
            r["examples_clean_vs_native"] = [f"{i}: {c[i]:.6g} vs {n[i]:.6g}" for i in idx[:4]]
        elif idx.size:
            r["examples_clean_vs_native"] = [f"{i}: {c[i]} vs {n[i]}" for i in idx[:4]]
        res[k] = r
    out["comparisons"][label] = res
Path("evidence/d4-clean-mask-vs-native-clc-701.json").write_text(json.dumps(out, indent=2)+"\n")
for label, res in out["comparisons"].items():
    print(label)
    for k, r in res.items():
        print(f"  {k:45s} {r['differing']:5d}/{r['real_cells']} {r['differing_pct']:6.2f}%  maxabs={r.get('max_abs_diff')} maxrel={r.get('max_rel_diff_vs_native')} chunkstarts={r['chunk_start_cells_differing']} first={r['first_indices'][:3]}")
