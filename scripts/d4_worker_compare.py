"""Compare Composite LC outputs of native replays run at different managed worker limits (D-4).

Reads the workspace written by ``native_benchmark.py`` (``results.jsonl`` and ``run-<k>-<limit>``
copies) and compares every run's per-cell Composite LC outputs against the first run at the
reference limit:

* ``Cells Center Manning's n`` (real cells only; virtual cells are point-sampled), and
* every dataset under ``Infiltration/`` and ``Percent Impervious/`` except face classifications.

Usage:
    python scripts/d4_worker_compare.py <workspace> <output.json> [--reference-limit 1]
"""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

PROJECT_HDF = "BaldEagleDamBrk.g09.hdf"
FAMILIES = ("Infiltration", "Percent Impervious")
CHUNK = 4000


def load(path):
    out = {}
    with h5py.File(path, "r") as f:
        areas = [k for k in f["Geometry/2D Flow Areas"] if isinstance(f["Geometry/2D Flow Areas"][k], h5py.Group)]
        area = areas[0]
        g = f[f"Geometry/2D Flow Areas/{area}"]
        real = int(g["Cells Center Coordinate"].shape[0])
        n_real = int(g["Infiltration/Cell Center Classifications"].shape[0])
        out["Cells Center Manning's n (real cells)"] = g["Cells Center Manning's n"][:n_real]
        for fam in FAMILIES:
            for key, obj in g[fam].items():
                if isinstance(obj, h5py.Dataset) and obj.ndim == 1 and obj.shape[0] == n_real:
                    out[f"{fam}/{key}"] = obj[()]
        meta = {"area": area, "total_cells": real, "real_cells": n_real,
                "composite_lc_attr": int(g.attrs.get("Composite LC", -1)),
                "property_tables_last_computed": g.attrs.get("Property Tables Last Computed", b"").decode()}
    return out, meta


def compare(ref, other):
    result = {}
    for key, a in ref.items():
        b = other[key]
        if a.dtype.kind == "f":
            same = (a.view(np.uint32) == b.view(np.uint32))
        else:
            same = a == b
        diff_idx = np.flatnonzero(~same)
        rec = {"n": int(a.size), "differing": int(diff_idx.size),
               "differing_pct": round(100.0 * diff_idx.size / a.size, 3),
               "first_indices": diff_idx[:10].tolist()}
        if a.dtype.kind == "f" and diff_idx.size:
            ok = np.isfinite(a) & np.isfinite(b) & ~same
            d = np.abs(a[ok].astype(np.float64) - b[ok].astype(np.float64))
            denom = np.abs(a[ok].astype(np.float64))
            rel = np.where(denom > 0, d / np.where(denom > 0, denom, 1), np.nan)
            rec["max_abs_diff"] = float(d.max()) if d.size else None
            rec["max_rel_diff"] = float(np.nanmax(rel)) if d.size else None
            rec["examples"] = [f"{i}: {a[i]!r} vs {b[i]!r}" for i in diff_idx[:5]]
        elif diff_idx.size:
            rec["examples"] = [f"{i}: {int(a[i])} vs {int(b[i])}" for i in diff_idx[:5]]
        if diff_idx.size:
            chunks = np.bincount(diff_idx // CHUNK, minlength=(a.size + CHUNK - 1) // CHUNK)
            rec["differing_by_4000_cell_chunk"] = chunks.tolist()
        result[key] = rec
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("workspace", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--reference-limit", type=int, default=1)
    p.add_argument("--extra", type=Path, nargs="*", default=[],
                   help="Additional native HDFs (e.g. the archived fixture run) to compare")
    args = p.parse_args()
    results = [json.loads(line) for line in (args.workspace / "results.jsonl").read_text().splitlines() if line]
    runs = []
    for index, r in enumerate(results, start=1):
        runs.append({"run": f"run-{index}-{r['limit']}", "limit": r["limit"], "environment": r["environment"],
                     "wall_seconds": round(r["wall_seconds"], 2), "native_phase_seconds": r["native_phase_seconds"],
                     "peak_active_child_threads": r["sampling"]["peak_active_child_threads"],
                     "sampled_child_cpu_seconds": r["sampling"]["sampled_child_cpu_seconds"],
                     "result_sha256": r["result_sha256"],
                     "path": args.workspace / f"run-{index}-{r['limit']}" / PROJECT_HDF})
    ref_run = next(r for r in runs if r["limit"] == args.reference_limit)
    ref, meta = load(ref_run["path"])
    report = {"defect": "D-4", "hecras_version": "7.0.1", "fixture": "bald-eagle-701 clc (g09, BaldEagleCr)",
              "reference_run": ref_run["run"], "meta": meta, "runs": []}
    for r in runs:
        data, m = load(r["path"])
        cmp = compare(ref, data)
        entry = {k: (str(v) if isinstance(v, Path) else v) for k, v in r.items() if k != "path"}
        entry["property_tables_last_computed"] = m["property_tables_last_computed"]
        entry["composite_lc_attr"] = m["composite_lc_attr"]
        entry["vs_reference"] = cmp
        entry["identical_to_reference"] = all(v["differing"] == 0 for v in cmp.values())
        report["runs"].append(entry)
    for extra in args.extra:
        data, m = load(extra)
        cmp = compare(ref, data)
        report.setdefault("extra", []).append({"label": extra.parent.name, "vs_reference": cmp,
                                               "identical_to_reference": all(v["differing"] == 0 for v in cmp.values())})
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for e in report["runs"]:
        diffs = {k: v["differing"] for k, v in e["vs_reference"].items()}
        print(e["run"], "identical" if e["identical_to_reference"] else diffs)
    for e in report.get("extra", []):
        print(e["label"], "identical" if e["identical_to_reference"] else {k: v["differing"] for k, v in e["vs_reference"].items()})


if __name__ == "__main__":
    main()
