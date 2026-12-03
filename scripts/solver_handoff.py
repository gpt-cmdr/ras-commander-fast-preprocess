"""P1.4/P1.5 solver handoff proof for Rust Stage 3 face tables on HEC-RAS 7.0.1.

For each case (a solved 7.0.1 fixture project) and variant, the script

1. copies the source project into ``<root>/<case>/<variant>/staged`` (the original
   folder is never modified);
2. for edited variants, rewrites the four coherent face datasets of the plan's 2D area
   in the staged ``.g##.hdf`` (``Faces Area Elevation Info``, ``Faces Area Elevation
   Values``, ``Faces Minimum Elevation``, ``Faces Low Elevation Centroid``) with a guarded
   writer: exact root File Version, ``Complete Geometry=True``, schema/shape/dtype and
   packed-range checks, finite non-negative hydraulic values, strictly increasing
   elevations, a full-file backup, in-place writes that keep dataset layout, filters and
   attributes, exact readback, and restoration of the file's mtime. No other dataset
   or attribute (cache, hash or date) is touched;
3. runs ``RasCmdr.compute_plan(plan, dest_folder=<variant>/run, force_rerun=True)``;
4. records whether HEC-RAS reported the mesh property tables as current or recomputed
   them, whether the written tables reached the plan HDF and the run's ``.g##.hdf``
   bit-for-bit, the compute messages, and cell WSE / face velocity (maximum summaries
   and full time series) against the baseline variant.

Variants:

* ``baseline``: unedited copy.
* ``identity``: native tables read from the HDF and written back unchanged.
* ``rust``: Rust Stage 3 outputs from ``stage3_emit`` (``--rust-dir``).
* ``canary-touched``: as ``canary`` but the ``.g##.hdf`` keeps the new write mtime
  (P1.5 acceptance condition).
* ``canary``: Rust tables with every Manning's n multiplied by ``--canary-n-factor``.
  It shows whether the solver consumes the written tables; without it, an
  identity or Rust run that matches the baseline could also mean HEC-RAS
  regenerated the tables.

HEC-RAS runs only through RAS Commander. The guarded writer lives here because RAS
Commander's ``HdfMesh.write_linux_tmp_face_property_tables`` is pinned to
``HEC-RAS 7.0 April 2026`` ``*.p##.tmp.hdf`` files and writes only Info/Values.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

REPO = Path(__file__).resolve().parent.parent
FILE_VERSION = "HEC-RAS 7.0.1 June 2026"
DATASETS = {
    "Faces Area Elevation Info": ("Faces_Area_Elevation_Info", np.int32, 2),
    "Faces Area Elevation Values": ("Faces_Area_Elevation_Values", np.float32, 4),
    "Faces Minimum Elevation": ("Faces_Minimum_Elevation", np.float32, 0),
    "Faces Low Elevation Centroid": ("Faces_Low_Elevation_Centroid", np.float32, 0),
}
NATIVE = Path(r"a local work folder")
CASES = {
    "ether-hollow-701": {
        "source": NATIVE / r"fixtures-20261022-remaining-native\ether_hollow_701_created_5min",
        "plan": "01", "geom_hdf": "EtherHollow.g01.hdf", "area": "DebrisFlowArea",
        "rust": "ether_hollow_701",
    },
    "bald-eagle-701": {
        "source": NATIVE / r"fixtures-20261022-followup-native\bald_eagle_701_observed_computed",
        "plan": "03", "geom_hdf": "BaldEagleDamBrk.g09.hdf", "area": "BaldEagleCr",
        "rust": "bald_eagle_701",
    },
}


def sha256(path: Path) -> str:
    with path.open("rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()


def area_tables(hdf: Path, area: str) -> dict[str, np.ndarray]:
    with h5py.File(hdf, "r") as f:
        g = f[f"Geometry/2D Flow Areas/{area}"]
        return {k: g[k][()] for k in DATASETS}


def area_attrs(hdf: Path, area: str) -> dict:
    with h5py.File(hdf, "r") as f:
        a = f[f"Geometry/2D Flow Areas/{area}"].attrs
        out = {}
        for k in a:
            v = a[k]
            if isinstance(v, bytes | np.bytes_):
                out[k] = v.decode(errors="replace")
            elif isinstance(v, np.ndarray):
                out[k] = hashlib.sha256(v.tobytes()).hexdigest()[:16] if v.size > 4 else v.tolist()
            else:
                out[k] = v.item() if hasattr(v, "item") else v
        return out


def load_rust(rust_dir: Path, area: str) -> dict[str, np.ndarray]:
    prefix = area.replace(" ", "_")
    out = {}
    for ds, (stem, dt, cols) in DATASETS.items():
        a = np.fromfile(rust_dir / f"{prefix}.{stem}.bin", dtype=np.dtype(dt).newbyteorder("<"))
        out[ds] = a.reshape(-1, cols) if cols else a
    return out


def validate_tables(t: dict[str, np.ndarray], faces: int) -> None:
    info, vals = t["Faces Area Elevation Info"], t["Faces Area Elevation Values"]
    if info.shape != (faces, 2) or vals.ndim != 2 or vals.shape[1] != 4:
        raise ValueError("face table shapes do not match the mesh")
    for k in ("Faces Minimum Elevation", "Faces Low Elevation Centroid"):
        if t[k].shape != (faces,):
            raise ValueError(f"{k} must have one value per face")
    starts, counts = info[:, 0].astype(np.int64), info[:, 1].astype(np.int64)
    if np.any(counts <= 0) or not np.array_equal(starts, np.concatenate(([0], np.cumsum(counts[:-1])))):
        raise ValueError("Info is not contiguous with positive counts")
    if starts[-1] + counts[-1] != vals.shape[0]:
        raise ValueError("Info does not cover Values exactly")
    if not np.isfinite(vals).all() or np.any(vals[:, 1:] < 0):
        raise ValueError("Values contain non-finite or negative Area/WP/n")
    z = vals[:, 0].astype(np.float64)
    same_face = np.repeat(np.arange(faces), counts)
    step = np.diff(z)
    if np.any(step[same_face[1:] == same_face[:-1]] <= 0):
        raise ValueError("elevations must strictly increase within each face")
    if not np.array_equal(t["Faces Minimum Elevation"], vals[starts, 0]):
        raise ValueError("Faces Minimum Elevation must equal each face's first table elevation")


def guarded_write(g_hdf: Path, area: str, tables: dict[str, np.ndarray], restore_mtime: bool = True) -> dict:
    """Write the four face datasets in place; keep layout, filters, attributes, mtime."""
    st = g_hdf.stat()
    with h5py.File(g_hdf, "r") as f:
        fv = f.attrs["File Version"].decode()
        if fv != FILE_VERSION:
            raise ValueError(f"root File Version {fv!r} != {FILE_VERSION!r}")
        if f["Geometry"].attrs.get("Complete Geometry", b"").decode().lower() != "true":
            raise ValueError("Complete Geometry is not True")
        g = f[f"Geometry/2D Flow Areas/{area}"]
        faces = g["Faces Cell Indexes"].shape[0]
        for k in DATASETS:
            ds = g[k]
            if ds.dtype != tables[k].dtype:
                raise TypeError(f"{k}: dtype {tables[k].dtype} != native {ds.dtype}")
        if g["Faces Area Elevation Values"].shape != tables["Faces Area Elevation Values"].shape:
            raise ValueError("Values row count changed; in-place write would need resizing")
    validate_tables(tables, faces)
    backup = g_hdf.with_name(g_hdf.name + ".pre-write.bak")
    shutil.copy2(g_hdf, backup)
    try:
        with h5py.File(g_hdf, "r+") as f:
            g = f[f"Geometry/2D Flow Areas/{area}"]
            for k in DATASETS:
                g[k][...] = tables[k]
        back = area_tables(g_hdf, area)
        for k in DATASETS:
            if back[k].tobytes() != tables[k].tobytes():
                raise RuntimeError(f"{k} failed exact readback")
    except Exception:
        shutil.copy2(backup, g_hdf)
        raise
    if restore_mtime:
        os.utime(g_hdf, ns=(st.st_atime_ns, st.st_mtime_ns))
    return {"backup": str(backup), "mtime_restored": restore_mtime,
            "sha256_before": sha256(backup), "sha256_after": sha256(g_hdf)}


def tables_equal(a: dict, b: dict) -> dict:
    return {k: bool(a[k].shape == b[k].shape and a[k].tobytes() == b[k].tobytes()) for k in DATASETS}


def results(plan_hdf: Path, area: str) -> dict[str, np.ndarray]:
    from ras_commander.hdf import HdfResultsMesh

    out = {}
    for var, key in (("Water Surface", "ts_wse"), ("Face Velocity", "ts_face_velocity")):
        da = HdfResultsMesh.get_mesh_timeseries(plan_hdf, area, var, truncate=False)
        out[key] = np.asarray(da.values)
    for var, key in (("Maximum Water Surface", "max_wse"), ("Maximum Face Velocity", "max_face_velocity")):
        df = HdfResultsMesh.get_mesh_summary_values(plan_hdf, var)
        df = df[df["mesh_name"] == area] if "mesh_name" in df.columns else df
        num = df.select_dtypes(include=[np.number])
        out[key] = num.to_numpy()
    return out


def compare_results(base: dict, other: dict) -> dict:
    out = {}
    for k, a in base.items():
        b = other[k]
        if a.shape != b.shape:
            out[k] = {"shape_mismatch": [list(a.shape), list(b.shape)]}
            continue
        fa, fb = a.astype(np.float64), b.astype(np.float64)
        nan_same = np.isnan(fa) == np.isnan(fb)
        d = np.abs(np.where(np.isnan(fa) | np.isnan(fb), 0.0, fa - fb))
        out[k] = {
            "shape": list(a.shape),
            "bitwise_equal": bool(a.tobytes() == b.tobytes()),
            "values_differing": int(np.sum(d > 0) + np.sum(~nan_same)),
            "max_abs_diff": float(d.max()) if d.size else 0.0,
            "mean_abs_diff": float(d.mean()) if d.size else 0.0,
        }
    return out


def message_summary(text: str, area: str) -> dict:
    lines = text.splitlines()
    tbl = [l.strip() for l in lines if area in l and ("table" in l.lower() or "current" in l.lower())]
    keep = ("Volume Accounting Error", "maximum cell wsel error", "ERROR", "WARNING", "UNSTABLE",
            "Complete Process", "Unsteady Flow Computations\t")
    return {
        "property_table_lines": tbl,
        "tables_reported_current": any("property tables are current" in l for l in tbl),
        "tables_recomputed": any("Computing 2D Flow Area" in l for l in tbl),
        "key_lines": [l.strip() for l in lines if any(k in l for k in keep)],
        "line_count": len(lines),
    }


def strip_volatile(text: str) -> list[str]:
    import re

    out = []
    for l in text.splitlines():
        if re.search(r"started at|Time\(hh|Complete Process|Computations\s*\t|Speed|x$|Completing Geometry|Preprocessing Geometry|Affinity", l):
            continue
        out.append(l.rstrip())
    return out


def run_variant(case: str, cfg: dict, variant: str, root: Path, rust_dir: Path, factor: float) -> dict:
    from ras_commander import RasCmdr, RasPrj, RasUtils, init_ras_project
    from ras_commander.hdf import HdfResultsPlan

    vdir = root / case / variant
    staged, run = vdir / "staged", vdir / "run"
    if vdir.exists():
        raise FileExistsError(vdir)
    shutil.copytree(cfg["source"], staged, ignore=RasUtils.ignore_windows_reserved)
    g_hdf = staged / cfg["geom_hdf"]
    area = cfg["area"]
    rec = {"case": case, "variant": variant, "staged": str(staged), "run": str(run),
           "staged_geom_sha256_before": sha256(g_hdf), "area_attrs_before": area_attrs(g_hdf, area)}
    written = area_tables(g_hdf, area)
    if variant != "baseline":
        if variant == "identity":
            tables = written
        else:
            tables = load_rust(rust_dir / cfg["rust"], area)
            rec["rust_equals_native_tables"] = tables_equal(tables, written)
            if variant.startswith("canary"):
                v = tables["Faces Area Elevation Values"].copy()
                v[:, 3] = (v[:, 3] * np.float32(factor)).astype(np.float32)
                tables = dict(tables, **{"Faces Area Elevation Values": v})
                rec["canary_n_factor"] = factor
        rec["write"] = guarded_write(g_hdf, area, tables, restore_mtime=variant != "canary-touched")
        written = tables
    rp = RasPrj()
    init_ras_project(staged, "7.0.1", ras_object=rp, hide_intro=True)
    t0 = time.perf_counter()
    res = RasCmdr.compute_plan(cfg["plan"], dest_folder=run, ras_object=rp, force_rerun=True)
    rec["wall_s"] = round(time.perf_counter() - t0, 2)
    rec["compute_success"] = bool(res)
    rp_run = RasPrj()
    init_ras_project(run, "7.0.1", ras_object=rp_run, hide_intro=True)
    row = rp_run.plan_df[rp_run.plan_df["plan_number"] == cfg["plan"]].iloc[0]
    plan_hdf = Path(row["HDF_Results_Path"])
    msgs = HdfResultsPlan.get_compute_messages(plan_hdf)
    (vdir / "compute_messages.txt").write_text(msgs, encoding="utf-8")
    rec["messages"] = message_summary(msgs, area)
    rec["plan_hdf"] = str(plan_hdf)
    rec["plan_hdf_tables_equal_written"] = tables_equal(area_tables(plan_hdf, area), written)
    run_g = run / cfg["geom_hdf"]
    rec["run_geom_tables_equal_written"] = tables_equal(area_tables(run_g, area), written)
    rec["area_attrs_after_run"] = area_attrs(run_g, area)
    rec["area_attrs_changed"] = sorted(
        k for k in rec["area_attrs_before"].keys() | rec["area_attrs_after_run"].keys()
        if rec["area_attrs_before"].get(k) != rec["area_attrs_after_run"].get(k))
    rec["_results"] = results(plan_hdf, area)
    rec["_messages_stable"] = strip_volatile(msgs)
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cases", nargs="+", default=list(CASES))
    ap.add_argument("--variants", nargs="+", default=["baseline", "identity", "rust", "canary"])
    # Local work root (HEC-RAS runs here). The 2026-11-23 runs are archived at a local work folder
    ap.add_argument("--root", type=Path, default=Path(r"a local work folder"))
    # Rust Stage 3 tables (read only; moved from a local work folder on 2026-11-28).
    ap.add_argument("--rust-dir", type=Path, default=Path(r"a local work folder"))
    ap.add_argument("--canary-n-factor", type=float, default=1.25)
    ap.add_argument("--evidence", type=Path, default=REPO / "evidence" / "solver-handoff-701.json")
    args = ap.parse_args()

    ev = {"hecras_version": "7.0.1", "api": "RasCmdr.compute_plan(dest_folder, force_rerun=True)",
          "handoff": "staged .g##.hdf face tables (P1.5 seam)",
          "cases": {}}
    for case in args.cases:
        cfg = CASES[case]
        recs = {v: run_variant(case, cfg, v, args.root, args.rust_dir, args.canary_n_factor)
                for v in args.variants}
        base = recs.get("baseline")
        for v, r in recs.items():
            if base is not None and v != "baseline":
                r["results_vs_baseline"] = compare_results(base["_results"], r["_results"])
                r["stable_messages_equal_baseline"] = r["_messages_stable"] == base["_messages_stable"]
                if not r["stable_messages_equal_baseline"]:
                    import difflib
                    r["message_diff"] = list(difflib.unified_diff(
                        base["_messages_stable"], r["_messages_stable"], lineterm="", n=0))[:60]
        ev["cases"][case] = {v: {k: x for k, x in r.items() if not k.startswith("_")}
                             for v, r in recs.items()}
        args.evidence.write_text(json.dumps(ev, indent=2, default=str), encoding="utf-8")
    print(json.dumps(ev, indent=2, default=str)[:20000])


if __name__ == "__main__":
    main()
