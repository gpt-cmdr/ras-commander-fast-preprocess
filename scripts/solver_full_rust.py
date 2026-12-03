"""Full-Rust Stage 2-4 solver proof and the D-4 hydraulic impact study on HEC-RAS 7.0.1.

Each variant copies a source project into ``<root>/<case>/<variant>/staged`` (originals are
never modified), optionally overlays fixture files, writes a Rust product bundle into the
staged ``.g##.hdf`` with ``scripts/hdf_writeback.py`` (guarded, validated, exact readback,
mtime restored), optionally adds uniform rain through ``RasUnsteady.ensure_2d_precipitation_boundary`` and
``RasUnsteady.set_precipitation_hyetograph``, and solves with
``RasCmdr.compute_plan(plan, dest_folder=<variant>/run, force_rerun=True)``.

Variants (``--variants``):

* ``baseline``: no write.
* ``rust``: the case's native-compatible bundle (``Stage2Options::native_compatible()``).
* ``corrected``: the case's corrected-default bundle (D-4/D-5 corrected).
* ``canary-cells``: the native-compatible bundle with every cell volume multiplied by
  ``--canary-volume-factor``; shows the solver reads the written cell tables.
* any variant name with the suffix ``+rain`` also applies ``--rain`` in/hr of uniform rain
  for ``--rain-hours`` to the plan's 2D area.

Compared against the case's baseline (``baseline`` or ``baseline+rain``): cell WSE and depth
time series and maxima, face velocity time series and maxima, compute messages and the
volume accounting tables (including infiltration where HEC-RAS reports it).

Bundles come from ``cargo run --release -p ras-commander-fast-preprocess-stage4 --example emit_products``.
HEC-RAS runs only through RAS Commander.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hdf_writeback  # noqa: E402
from solver_handoff import compare_results, message_summary, sha256, strip_volatile  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
NATIVE = Path(r"a local work folder")
# Read-only bundles, moved from a local work folder on 2026-11-28.
BUNDLES = Path(r"a local work folder")
CLC = Path(r"a local work folder")
CASES = {
    "ether-hollow-701": {
        "source": NATIVE / r"fixtures-20261022-remaining-native\ether_hollow_701_created_5min",
        "plan": "01", "geom_hdf": "EtherHollow.g01.hdf", "area": "DebrisFlowArea",
        "bundles": {"rust": "ether-hollow-native"},
    },
    "bald-eagle-701": {
        "source": NATIVE / r"fixtures-20261022-followup-native\bald_eagle_701_observed_computed",
        "plan": "03", "geom_hdf": "BaldEagleDamBrk.g09.hdf", "area": "BaldEagleCr",
        "bundles": {"rust": "bald-eagle-native"},
    },
    # Bald Eagle p03 with the Composite LC geometry of the be701-clc fixture (g09 text and its
    # native preprocessed .g09.hdf); the rest of the project is the solved source.
    "bald-eagle-clc": {
        "source": NATIVE / r"fixtures-20261022-followup-native\bald_eagle_701_observed_computed",
        "overlay": [CLC / "BaldEagleDamBrk.g09", CLC / "BaldEagleDamBrk.g09.hdf"],
        "plan": "03", "geom_hdf": "BaldEagleDamBrk.g09.hdf", "area": "BaldEagleCr",
        "bundles": {"rust": "clc-native", "corrected": "clc-corrected"},
    },
}


def canary_bundle(src: Path, dst: Path, factor: float) -> Path:
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst)
    m = json.loads((dst / "manifest.json").read_text(encoding="utf-8"))
    for e in m["datasets"]:
        if e["dataset"] == "Cells Volume Elevation Values":
            p = dst / e["file"]
            a = np.fromfile(p, dtype=np.dtype(e["dtype"])).reshape(e["shape"])
            a[:, 1] = (a[:, 1] * np.float32(factor)).astype(np.float32)
            a.tofile(p)
    m["mode"] = f"{m['mode']}+canary-cell-volume-x{factor}"
    (dst / "manifest.json").write_text(json.dumps(m, indent=2), encoding="utf-8")
    return dst


def results(plan_hdf: Path, area: str, geom_hdf: Path) -> dict[str, np.ndarray]:
    from ras_commander.hdf import HdfResultsMesh

    out = {}
    wse = np.asarray(HdfResultsMesh.get_mesh_timeseries(plan_hdf, area, "Water Surface", truncate=False).values)
    vel = np.asarray(HdfResultsMesh.get_mesh_timeseries(plan_hdf, area, "Face Velocity", truncate=False).values)
    with h5py.File(geom_hdf, "r") as f:
        zmin = f[f"Geometry/2D Flow Areas/{area}/Cells Minimum Elevation"][()]
    zmin = zmin[: wse.shape[1]].astype(np.float64)
    depth = np.maximum(wse.astype(np.float64) - zmin[None, :], 0.0)
    out["ts_wse"], out["ts_depth"], out["ts_face_velocity"] = wse, depth, vel
    out["max_wse_ts"] = np.nanmax(wse, axis=0)
    out["max_depth_ts"] = np.nanmax(depth, axis=0)
    out["max_abs_face_velocity_ts"] = np.nanmax(np.abs(vel), axis=0)
    for var, key in (("Maximum Water Surface", "max_wse"), ("Maximum Face Velocity", "max_face_velocity")):
        df = HdfResultsMesh.get_mesh_summary_values(plan_hdf, var)
        df = df[df["mesh_name"] == area] if "mesh_name" in df.columns else df
        out[key] = df.select_dtypes(include=[np.number]).to_numpy()
    return out


def volume_accounting(plan_hdf: Path) -> dict:
    """Every attribute of the plan HDF volume-accounting groups (1D/2D/overall)."""
    out = {}
    with h5py.File(plan_hdf, "r") as f:
        root = "Results/Unsteady/Summary/Volume Accounting"
        if root not in f:
            return out

        def visit(name, obj):
            attrs = {k: (v.decode(errors="replace") if isinstance(v, bytes) else
                         (v.item() if hasattr(v, "item") and np.size(v) == 1 else np.asarray(v).tolist()))
                     for k, v in obj.attrs.items()}
            if attrs:
                out[name] = attrs
            if isinstance(obj, h5py.Dataset) and obj.dtype.names:
                out[name + " (table)"] = {n: obj[n].tolist() for n in obj.dtype.names}

        out["."] = {k: (v.decode(errors="replace") if isinstance(v, bytes) else
                        (v.item() if hasattr(v, "item") and np.size(v) == 1 else np.asarray(v).tolist()))
                    for k, v in f[root].attrs.items()}
        f[root].visititems(visit)
    return out


def run_variant(case: str, cfg: dict, variant: str, args) -> dict:
    from ras_commander import RasCmdr, RasPrj, RasUnsteady, RasUtils, init_ras_project
    from ras_commander.hdf import HdfResultsPlan

    base_variant, rain = variant.removesuffix("+rain"), variant.endswith("+rain")
    vdir = args.root / case / variant.replace("+", "_")
    staged, run = vdir / "staged", vdir / "run"
    if vdir.exists():
        raise FileExistsError(vdir)
    shutil.copytree(cfg["source"], staged, ignore=RasUtils.ignore_windows_reserved)
    for f in cfg.get("overlay", []):
        shutil.copy2(f, staged / f.name)
    g_hdf = staged / cfg["geom_hdf"]
    area = cfg["area"]
    rec = {"case": case, "variant": variant, "staged": str(staged), "run": str(run),
           "staged_geom_sha256_before": sha256(g_hdf)}
    if base_variant != "baseline":
        name = cfg["bundles"]["rust" if base_variant == "canary-cells" else base_variant]
        bundle = BUNDLES / name
        if base_variant == "canary-cells":
            bundle = canary_bundle(bundle, vdir / "bundle-canary", args.canary_volume_factor)
            rec["canary_volume_factor"] = args.canary_volume_factor
        rec["bundle"] = str(bundle)
        rec["writeback"] = hdf_writeback.write_back(g_hdf, bundle, restore_mtime=True)
    rp = RasPrj()
    init_ras_project(staged, "7.0.1", ras_object=rp, hide_intro=True)
    if rain:
        import pandas as pd

        row = rp.plan_df[rp.plan_df["plan_number"] == cfg["plan"]].iloc[0]
        u = str(row.get("unsteady_number") or row.get("Flow File")).lstrip("u")
        u_path = next(staged.glob(f"*.u{u}"))
        g_text = staged / cfg["geom_hdf"].removesuffix(".hdf")
        # Inline area-wide precipitation boundary with a uniform-rate hyetograph over the
        # simulation window (the constant Met BC mode fails natively on this plan with
        # "Error processing event conditions").
        made = RasUnsteady.ensure_2d_precipitation_boundary(u_path, g_text, area_2d=area, ras_object=rp)
        step, hours = 0.25, args.rain_hours
        h = np.arange(step, hours + 1e-9, step)
        inc = np.full(h.size, args.rain * step)
        RasUnsteady.set_precipitation_hyetograph(
            u_path, pd.DataFrame({"hour": h, "incremental_depth": inc, "cumulative_depth": np.cumsum(inc)}),
            boundary_name=area, ras_object=rp)
        rec["precipitation"] = {"mode": "inline 2D area hyetograph", "in_per_hr": args.rain, "hours": hours,
                                "interval_hr": step, "total_in": float(inc.sum()), "unsteady": u_path.name,
                                "boundary_created": bool(made.get("created")) if isinstance(made, dict) else None}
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
    run_g = run / cfg["geom_hdf"]
    rec["run_geom_sha256"] = sha256(run_g)
    if base_variant != "baseline":
        m, arrays = hdf_writeback.load_bundle(Path(rec["bundle"]))
        with h5py.File(plan_hdf, "r") as fp, h5py.File(run_g, "r") as fg:
            eq_plan, eq_geom = {}, {}
            for (a, ds), x in arrays.items():
                key = f"Geometry/2D Flow Areas/{a}/{ds}"
                eq_geom[ds] = bool(key in fg and fg[key][()].tobytes() == x.tobytes())
                eq_plan[ds] = bool(key in fp and fp[key][()].tobytes() == x.tobytes()) if key in fp else None
        rec["run_geom_equals_written"] = eq_geom
        rec["plan_hdf_equals_written"] = eq_plan
    rec["volume_accounting"] = volume_accounting(plan_hdf)
    rec["_results"] = results(plan_hdf, area, run_g)
    rec["_messages_stable"] = strip_volatile(msgs)
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cases", nargs="+", default=["ether-hollow-701", "bald-eagle-701"])
    ap.add_argument("--variants", nargs="+", default=["baseline", "rust", "canary-cells"])
    # Local work root (HEC-RAS runs here). The 2026-11-23 runs are archived at a local work folder
    ap.add_argument("--root", type=Path, default=Path(r"a local work folder"))
    ap.add_argument("--rain", type=float, default=1.0, help="uniform rain rate for +rain variants, in/hr")
    ap.add_argument("--rain-hours", type=float, default=2.0, help="rain duration from simulation start, hours")
    ap.add_argument("--canary-volume-factor", type=float, default=1.05)
    ap.add_argument("--evidence", type=Path, default=REPO / "evidence" / "solver-full-rust-701.json")
    ap.add_argument("--save-results", type=Path, help="directory for per-variant result arrays (.npz)")
    args = ap.parse_args()

    ev = {"hecras_version": "7.0.1", "api": "RasCmdr.compute_plan(dest_folder, force_rerun=True)",
          "writer": "scripts/hdf_writeback.py", "cases": {}}
    for case in args.cases:
        cfg = CASES[case]
        recs = {}
        for v in args.variants:
            recs[v] = run_variant(case, cfg, v, args)
            if args.save_results:
                args.save_results.mkdir(parents=True, exist_ok=True)
                np.savez_compressed(args.save_results / f"{case}.{v.replace('+', '_')}.npz", **recs[v]["_results"])
        for v, r in recs.items():
            base = recs.get("baseline+rain" if v.endswith("+rain") else "baseline")
            if base is not None and base is not r:
                r["baseline"] = base["variant"]
                r["results_vs_baseline"] = compare_results(base["_results"], r["_results"])
                r["stable_messages_equal_baseline"] = r["_messages_stable"] == base["_messages_stable"]
                if not r["stable_messages_equal_baseline"]:
                    import difflib
                    r["message_diff"] = list(difflib.unified_diff(
                        base["_messages_stable"], r["_messages_stable"], lineterm="", n=0))[:80]
        ev["cases"][case] = {v: {k: x for k, x in r.items() if not k.startswith("_")} for v, r in recs.items()}
        args.evidence.write_text(json.dumps(ev, indent=2, default=str), encoding="utf-8")
    print(json.dumps({c: {v: {k: r.get(k) for k in ("compute_success", "wall_s", "stable_messages_equal_baseline")}
                          for v, r in vs.items()} for c, vs in ev["cases"].items()}, indent=2))


if __name__ == "__main__":
    main()
