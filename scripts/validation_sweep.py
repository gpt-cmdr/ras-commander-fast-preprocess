r"""Workstream J: validate ``ras-preprocess all`` against fresh native HEC-RAS 7.0.1 oracles on many models.

Every HEC-RAS action goes through RAS Commander. Steps per case (each writes a done marker in its
workspace, so the driver is resume-safe; ``--force`` reruns a step):

* ``prep``   copy the source project (no plan results, only the target geometry HDF) to
             ``<root>/m/<id>/src``; optionally apply a variant (2D flow-area settings through
             ``GeomStorage.set_2d_flow_area_settings``); convert the authored geometry to 7.0.1 with
             ``GeomPreprocessor.run_geometry_preprocessor(plan)`` (cloning a plan with
             ``RasPlan.clone_plan`` when no plan uses the geometry); keep the result as
             ``pristine/``. Models already in 7.0.1 format are copied unchanged.
* ``oracle`` restore the pristine HDF and run ``RasMap.recompute_property_tables``; keep the result as
             ``<name>.g##.oracle.hdf`` beside the project (layers resolve relative to the HDF), hash
             every tracked dataset (``scripts/oracle.py``).
* ``rust``   ``ras-preprocess all <oracle> --compare --out <bundle> --report r.json`` for each
             variant (sort, units, mode), then compare every dataset of the primary bundle with the
             oracle bitwise (Stage 2 classifications are not in ``--compare``).

Results go to ``<root>/m/<id>/*.json`` and ``evidence/validation/<id>.json``.

``<root>`` (``VALIDATION_ROOT``, default `a local work folder`) is the local
work tree and must be on a local disk. The finished cases were moved to the NAS on 2026-11-28
(``FAST_PREPROCESS_ORACLE_ROOT``, default `a local work folder`;
see ``scripts/data_roots.py``). ``run`` stages a case from there into ``<root>/m/<id>`` before its
first step when the local copy is absent; it never runs HEC-RAS or writes in the NAS copy.
``list``, ``summary`` and ``publish`` only read, and fall back to the NAS copy of a case that is not
staged locally.

    python scripts/validation_sweep.py run <id>... [--steps prep,oracle,rust] [--force STEP]
    python scripts/validation_sweep.py list
    python scripts/validation_sweep.py summary
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
EBFE_ROOT = Path(os.environ.get("RAS_COMMANDER_EBFE_ROOT", "."))
import re
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from oracle import capture  # noqa: E402
from ebfe_inventory import inventory  # noqa: E402
from data_roots import ORACLE_ROOT, require_local, stage_tree  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ.get("VALIDATION_ROOT", r"a local work folder"))
CLI = Path(os.environ.get("RAS_PREPROCESS_BIN", r"a local work folder"))
EVIDENCE = REPO / "evidence" / "validation"
VERSION = "7.0.1"
EX = ROOT / "pristine_examples"
BE = EX / "BaldEagleCrkMulti2D"

# Directories never copied (results, backups, scratch). Matched by robocopy /XD on names.
XD = ["Backup", "backup", "Output", "FloodOutputRaster", "Results", "Maps", "Map", ".git"]


def case(id, src, project, geom, plan=None, proj_rel=".", delivered="6.x", xd=(), timeout=1800,
         max_wait=3600, variants=None, settings=None, clone_from=None, features="", copy="full"):
    return {"id": id, "src": Path(src), "proj_rel": proj_rel, "project": project, "geom": geom,
            "plan": plan, "delivered": delivered, "xd": list(xd), "timeout": timeout,
            "max_wait": max_wait, "variants": variants, "settings": settings,
            "clone_from": clone_from, "features": features, "copy": copy}


SMALL_VARIANTS = [
    {"name": "introsort", "sort": "introsort", "primary": True},
    {"name": "legacy", "sort": "legacy"},
]
SI_VARIANTS = SMALL_VARIANTS + [{"name": "introsort-us", "sort": "introsort", "units": "us"}]
CLC_VARIANTS = SMALL_VARIANTS + [{"name": "corrected", "sort": "introsort", "mode": "corrected"}]
LARGE_VARIANTS = [{"name": "introsort", "sort": "introsort", "primary": True}]

L = Path(os.environ.get("LWI_ARCHIVE_ROOT", "<lwi-archive>"))
SCIENCEBASE_ROOT = Path(os.environ.get("RAS_SCIENCEBASE_ROOT", "<sciencebase-root>"))
CASES = {c["id"]: c for c in [
    # --- RasExamples (7.0 example set) ---
    case("be-g01", BE, "BaldEagleDamBrk", "g01", "01"),
    case("be-g02", BE, "BaldEagleDamBrk", "g02", None, clone_from="01"),
    case("be-g03", BE, "BaldEagleDamBrk", "g03", "05"),
    case("be-g06", BE, "BaldEagleDamBrk", "g06", "13"),
    case("be-g08", BE, "BaldEagleDamBrk", "g08", "15"),
    case("be-g09", BE, "BaldEagleDamBrk", "g09", "03"),
    case("be-g10", BE, "BaldEagleDamBrk", "g10", "17"),
    case("be-g11", BE, "BaldEagleDamBrk", "g11", "18"),
    case("be-g12", BE, "BaldEagleDamBrk", "g12", "19"),
    case("be-g13", BE, "BaldEagleDamBrk", "g13", "04"),
    case("muncie-g02", EX / "Muncie", "Muncie", "g02", "03"),
    case("muncie-g04", EX / "Muncie", "Muncie", "g04", "04"),
    case("chippewa-g01", EX / "Chippewa_2D", "Chippewa_2D", "g01", "02", variants=CLC_VARIANTS),
    case("weise-g08", EX / "Weise_2D", "Weise", "g08", "01", variants=SI_VARIANTS),
    case("davis-g02", EX / "Davis", "DavisStormSystem", "g02", "02"),
    # Variants: Composite LC and Multiple Face Mann n switched on through RAS Commander.
    case("be-g01-clcmfn", BE, "BaldEagleDamBrk", "g01", "01", variants=CLC_VARIANTS,
         settings={"spatially_varied_mann_on_faces": True, "composite_classification": True}),
    case("be-g09-clcmfn", BE, "BaldEagleDamBrk", "g09", "03", variants=CLC_VARIANTS,
         settings={"spatially_varied_mann_on_faces": True, "composite_classification": True}),
    # --- LWI ---
    case("lwi-elc-g03", L / "Region 6/ELC_Design_Storm_20250628/Model/EC_RAS", "EC_ELouisianaCoastal", "g03"),
    case("lwi-bt-g17", L / "Region 5/TO4_Final_Deliverables/BayouTeche/Models/HEC-RAS/DesignStorm",
         "BT_BayouTeche", "g17", variants=LARGE_VARIANTS, copy="targeted", timeout=14400, max_wait=14400),
    case("lwi-lg-g02", L / "Region 6/LG_Design_Storm_20250628/HUC8_08070300/LG_RAS", "LG_08070300", "g02", copy="targeted",
         variants=LARGE_VARIANTS, timeout=14400, max_wait=14400),
    case("lwi-ve-g01", L / "Region 5/TO4_Final_Deliverables/Vermilion/R05_VE_HEC-RAS/Final Design Storm",
         "VE_VermilionRiver", "g01", variants=LARGE_VARIANTS, copy="targeted", timeout=14400, max_wait=14400),
    case("lwi-ta-chappepeela", L / "Region 7/Tangipahoa/Models/RAS/TA_ChappepeelaCreek", "TA_ChappepeelaCreek",
         "g01", copy="targeted"),
    # --- eBFE / BLE and other public models ---
    case("ebfe-amite-wa1", str(EBFE_ROOT / "Amite_08070202/RAS Model/WA1"), "WA1_LA", "g01",
         xd=["SOURCE"]),
    case("ebfe-amite-wa2", str(EBFE_ROOT / "Amite_08070202/RAS Model/WA2"), "WA2", "g01",
         xd=["SOURCE"], variants=LARGE_VARIANTS),
    case("ebfe-amite-wa4", str(EBFE_ROOT / "Amite_08070202/RAS Model/WA4"), "WA4", "g01", copy="targeted",
         xd=["SOURCE"], variants=LARGE_VARIANTS, timeout=14400, max_wait=14400),
    case("ebfe-maurepas", str(EBFE_ROOT / "LakeMaurepas_08070204/RAS Model/Hydraulics"),
         "Lake_Maurepas", "g01", max_wait=7200),
    case("ebfe-upgu3", str(EBFE_ROOT / "UpperGuadalupe_12100201/RAS Model/UPGU3"),
         "UPGU3", "g01", variants=LARGE_VARIANTS, timeout=14400, max_wait=14400),
    case("ebfe-cummins10m", str(EBFE_ROOT / "Cummins2D"), "Cummins2D", "g01", "01",
         delivered="7.0.1", xd=["breakline_stage_20261106T215125Z", "breakline_stage_20261106T215504Z",
                                "breakline_stage_20261106T215841Z", "polygon_repair_20261106T221512Z"],
         variants=SI_VARIANTS),
    case("usgs-ithaca", str(SCIENCEBASE_ROOT / "Cayuga Inlet NY/IthacaInun_HECRAS_Model"),
         "IthacaInun", "g01"),
    case("usgs-safb", str(SCIENCEBASE_ROOT / "silver-creek-safb/model_run_files/HEC-RAS_model"),
         "SAFB_RAS2D", "g01", copy="targeted"),
]}


# ----------------------------------------------------------------------------- helpers

# Set by `main` for the read-only commands: a case not staged locally is read from ORACLE_ROOT.
READ_ONLY = False


def ws(c) -> Path:
    local = ROOT / "m" / c["id"]
    if READ_ONLY and not local.exists() and (ORACLE_ROOT / c["id"]).exists():
        return ORACLE_ROOT / c["id"]
    return local


def stage_case(c) -> None:
    """Make the local work tree of a case, staging the NAS copy of a finished case into it."""
    local = require_local(ROOT / "m" / c["id"], f"validation work tree of {c['id']}")
    nas = ORACLE_ROOT / c["id"]
    if not local.exists() and nas.is_dir():
        print(f"staging {nas} -> {local}", flush=True)
        rec = stage_tree(nas, local)
        log(c, f"staged from {nas} ({rec['bytes'] / 1e9:.2f} GB, robocopy rc={rec['robocopy_rc']})")
    local.mkdir(parents=True, exist_ok=True)


def paths(c) -> dict:
    w = ws(c)
    proj_rel = c["proj_rel"]
    cd = w / "copy.done"
    if cd.exists():
        proj_rel = json.loads(cd.read_text()).get("proj_rel", proj_rel)
    proj = w / "src" / proj_rel
    name = f"{c['project']}.{c['geom']}"
    return {"ws": w, "proj": proj, "prj": proj / f"{c['project']}.prj", "g_text": proj / name,
            "g_hdf": proj / f"{name}.hdf", "pristine": w / "pristine" / f"{name}.hdf",
            "oracle": proj / f"{name}.oracle.hdf", "name": name}


def log(c, msg: str) -> None:
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{c['id']}] {msg}"
    print(line, flush=True)
    ws(c).mkdir(parents=True, exist_ok=True)
    with (ws(c) / "log.txt").open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


# `VALIDATION_RUST_TAG=<tag>` keeps a second Rust run (another binary) beside the baseline:
# its records are `rust-<tag>.done.json` / `rust-<tag>.error.json` and `rust-<tag>/`.
RUST_TAG = os.environ.get("VALIDATION_RUST_TAG", "").strip()


def step_file(step: str) -> str:
    return f"rust-{RUST_TAG}" if step == "rust" and RUST_TAG else step


def done(c, step) -> Path:
    return ws(c) / f"{step_file(step)}.done.json"


def write_json(p: Path, obj) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, default=str) + "\n", encoding="utf-8")
    os.replace(tmp, p)


def sha256(p: Path) -> str:
    with p.open("rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()


def disk_free_gb(p: Path = ROOT) -> float:
    return shutil.disk_usage(p).free / 1e9


def geometry_text_features(g_text: Path) -> dict:
    if not g_text.exists():
        return {}
    t = g_text.read_text(encoding="latin-1", errors="replace")
    count = lambda pat: len(re.findall(pat, t, re.M))  # noqa: E731
    return {
        "breaklines": count(r"^BreakLine Name="),
        "refinement_regions": count(r"^Refinement Region Name=|^Region Name="),
        "lcmann_region_tables": count(r"^LCMann Region Name="),
        "lcmann_table_rows_header": re.findall(r"^LCMann Table=\s*(\d+)", t, re.M)[:3],
        "connections": count(r"^Connection="),
        "storage_areas_2d": count(r"^Storage Area Is2D=\s*-?1"),
        "program_version": (re.findall(r"^Program Version=(.*)$", t, re.M) or [None])[0],
    }


# ----------------------------------------------------------------------------- prep

def unc_drive_map() -> dict:
    """``\\\\server\\share`` -> ``X:`` for every mapped network drive (``net use``)."""
    out = {}
    r = subprocess.run(["net", "use"], capture_output=True, text=True)
    for line in r.stdout.splitlines():
        m = re.search(r"\b([A-Z]:)\s+(\\\\\S+)", line)
        if m:
            out[m.group(2)] = m.group(1)
    return out


def copy_targeted(c) -> dict:
    """Top-level project files (no HDF, < 2 GB), the target geometry HDF and every layer it references
    (terrain sources, land cover, infiltration, soils, virtual dependencies; `stage_local.Resolver`).
    The layout is mirrored from the common ancestor of all files, so relative references stay valid."""
    from stage_local import Resolver, geometry_refs

    src = Path(c["src"]) / c["proj_rel"]
    g_src = src / f"{c['project']}.{c['geom']}.hdf"
    res = Resolver([], src)
    for ref in geometry_refs(g_src):
        q = res.find(src, ref)
        if q is not None:
            res.add(q, f"geometry reference {ref}")
    # A terrain HDF names its sources; a same-stem raster beside it is not read (VE: 24.5 GB).
    terrains = {why.rsplit(" of ", 1)[1] for why in res.files.values() if why.startswith("terrain source ")}
    res.files = {k: v for k, v in res.files.items()
                 if not (v.startswith("raster of ") and v[len("raster of "):] in terrains)}
    files = [f for f in src.iterdir() if f.is_file() and f.suffix.lower() != ".hdf" and f.stat().st_size < 2e9]
    files.append(g_src)
    allf = [Path(os.path.abspath(f)) for f in files] + list(res.files)
    unc = unc_drive_map()

    def norm(q: Path) -> Path:  # Resolver resolves mapped drives to UNC paths; map them back
        s = str(q)
        for root, drive in unc.items():
            if s.lower().startswith(root.lower()):
                return Path(drive + s[len(root):])
        return q
    allf = [norm(f) for f in allf]
    root = Path(os.path.commonpath([str(f) for f in allf] + [str(norm(Path(os.path.abspath(src))))]))
    dst_root = ws(c) / "src"
    t0 = time.perf_counter()
    copied = 0
    for f in allf:
        d = dst_root / f.relative_to(root)
        d.parent.mkdir(parents=True, exist_ok=True)
        if not (d.exists() and d.stat().st_size == f.stat().st_size):
            r = subprocess.run(["robocopy", str(f.parent), str(d.parent), f.name, "/J", "/R:1", "/W:1",
                                "/NFL", "/NDL", "/NP", "/NJH", "/NJS"], capture_output=True, text=True)
            if r.returncode >= 8:
                raise RuntimeError(f"robocopy {f} rc={r.returncode} {r.stdout[-1000:]}")
        copied += f.stat().st_size
    proj_rel = str(norm(Path(os.path.abspath(src))).relative_to(root))
    delivered = ws(c) / "delivered" / g_src.name
    delivered.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(g_src, delivered)
    return {"mode": "targeted", "root": str(root), "proj_rel": proj_rel, "files": len(allf),
            "copied_bytes": copied, "seconds": round(time.perf_counter() - t0, 1),
            "missing": res.missing, "layers": {str(k): v for k, v in res.files.items()},
            "delivered_hdf": str(delivered), "delivered_sha256": sha256(delivered)}


def copy_project(c) -> dict:
    if c.get("copy") == "targeted":
        return copy_targeted(c)
    p = paths(c)
    dst = p["ws"] / "src"
    xd = XD + c["xd"]
    cmd = ["robocopy", str(c["src"]), str(dst), "/E", "/R:1", "/W:1", "/NFL", "/NDL", "/NP", "/MT:8",
           "/XF", "*.p??.hdf", "*.g??.hdf", "*.tmp.hdf", "*.p??.tmp.hdf", "*.oracle*.hdf", "*.bak",
           "/XD", *xd]
    t0 = time.perf_counter()
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode >= 8:
        raise RuntimeError(f"robocopy failed rc={r.returncode}\n{r.stdout[-3000:]}\n{r.stderr}")
    src_hdf = Path(c["src"]) / c["proj_rel"] / f"{p['name']}.hdf"
    delivered = None
    if src_hdf.exists():
        (p["ws"] / "delivered").mkdir(parents=True, exist_ok=True)
        delivered = p["ws"] / "delivered" / src_hdf.name
        shutil.copy2(src_hdf, delivered)
        shutil.copy2(src_hdf, p["g_hdf"])
    size = sum(f.stat().st_size for f in dst.rglob("*") if f.is_file())
    return {"robocopy_rc": r.returncode, "seconds": round(time.perf_counter() - t0, 1),
            "copied_bytes": size, "delivered_hdf": str(delivered) if delivered else None,
            "delivered_sha256": sha256(delivered) if delivered else None}


def step_prep(c) -> dict:
    from ras_commander import init_ras_project, RasPlan
    from ras_commander.geom.GeomPreprocessor import GeomPreprocessor

    p = paths(c)
    rec: dict = {"case": c["id"], "step": "prep", "source": str(c["src"]), "features_note": c["features"]}
    if disk_free_gb() < 100:
        raise RuntimeError(f"D: free space {disk_free_gb():.0f} GB < 100 GB; stopping")
    if not (p["ws"] / "copy.done").exists():
        log(c, f"copying {c['src']}")
        rec["copy"] = copy_project(c)
        (p["ws"] / "copy.done").write_text(json.dumps(rec["copy"], default=str))
    else:
        rec["copy"] = json.loads((p["ws"] / "copy.done").read_text())
    p = paths(c)  # the targeted copy records the project's relative folder
    if p["g_hdf"].exists():
        try:
            rec["delivered_inventory"] = summarize_inventory(inventory(p["g_hdf"]))
        except Exception as e:  # noqa: BLE001
            rec["delivered_inventory"] = {"error": repr(e)}
    rec["text_features"] = geometry_text_features(p["g_text"])
    ras = init_ras_project(p["proj"], VERSION)
    plan = c["plan"]
    if plan is None:
        pdf = ras.plan_df
        users = pdf[pdf["geometry_number"].astype(str).str.zfill(2) == c["geom"][1:]]
        if len(users):
            plan = str(users.iloc[0]["plan_number"]).zfill(2)
        elif c["clone_from"]:
            plan = RasPlan.clone_plan(c["clone_from"], new_plan_shortid=f"J{c['geom']}", geometry=c["geom"][1:],
                                      ras_object=ras)
            rec["cloned_plan"] = {"from": c["clone_from"], "new": plan}
            ras = init_ras_project(p["proj"], VERSION)
        else:
            raise RuntimeError(f"no plan uses {c['geom']}; plans: {pdf[['plan_number', 'geometry_number']].to_dict('records')}")
    rec["plan"] = plan
    rec["plans_sharing_geometry"] = [str(x).zfill(2) for x, g in zip(ras.plan_df["plan_number"], ras.plan_df["geometry_number"])
                                     if str(g).zfill(2) == c["geom"][1:]]
    if c["settings"]:
        from ras_commander import GeomStorage
        areas = GeomStorage.get_2d_flow_area_settings(p["g_text"])
        rec["settings_before"] = areas.to_dict("records")
        for name in areas["name"]:
            GeomStorage.set_2d_flow_area_settings(p["g_text"], name, **c["settings"])
        rec["settings_after"] = GeomStorage.get_2d_flow_area_settings(p["g_text"]).to_dict("records")
        log(c, f"applied 2D area settings {c['settings']}")
    if c["delivered"] != VERSION or c["settings"]:
        log(c, f"run_geometry_preprocessor plan {plan} (7.0.1)")
        t0 = time.perf_counter()
        res = GeomPreprocessor.run_geometry_preprocessor(plan, ras_object=ras, max_wait=c["max_wait"])
        rec["geometry_preprocessor"] = {
            "success": bool(res), "seconds": round(time.perf_counter() - t0, 1),
            **{k: getattr(res, k, None) for k in ("error", "error_count", "warning_count", "first_error_line",
                                                   "return_code", "timed_out", "output_changed",
                                                   "executable_sha256", "elapsed_seconds")},
            "stdout_tail": (getattr(res, "stdout", "") or "")[-3000:],
        }
        log(c, f"geometry preprocessor success={bool(res)} error={getattr(res, 'error', None)} "
               f"{rec['geometry_preprocessor']['seconds']} s")
        if not p["g_hdf"].exists():
            raise RuntimeError("geometry preprocessor wrote no geometry HDF")
    rec["converted"] = c["delivered"] != VERSION or bool(c["settings"])
    try:
        has_areas = bool(inventory(p["g_hdf"])["areas"])
    except Exception:  # noqa: BLE001
        has_areas = False
    delivered = Path(rec["copy"].get("delivered_hdf") or "")
    if not has_areas and delivered.is_file() and c.get("allow_delivered_mesh", True):
        # 7.0.1 could not re-mesh the authored geometry ("Error generating Mesh"). Keep the
        # delivered mesh: the Mapper recompute still gives native 7.0.1 property tables for it.
        shutil.copy2(delivered, p["g_hdf"])
        rec["converted"] = False
        rec["fallback"] = "delivered geometry HDF (7.0.1 conversion failed); Mapper recompute on the delivered mesh"
        log(c, rec["fallback"])
    p["pristine"].parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(p["g_hdf"], p["pristine"])
    rec["pristine_sha256"] = sha256(p["pristine"])
    inv = inventory(p["pristine"])
    rec["pristine_inventory"] = summarize_inventory(inv)
    if not inv["areas"]:
        raise RuntimeError("converted geometry has no 2D flow areas")
    return rec


def summarize_inventory(inv: dict) -> dict:
    out = {k: inv.get(k) for k in ("file_version", "units", "terrain_ref", "land_cover_ref", "infiltration_ref",
                                     "total_cells", "total_faces")}
    t = inv.get("terrain") or {}
    out["terrain"] = {"sources": [(s["name"], s.get("size_mb")) for s in t.get("sources", [])],
                      "stitch_tin": t.get("has_stitch_tin")}
    try:
        with h5py.File(t["path"], "r") as f:
            m = f.get("Modifications")
            out["terrain"]["root_modifications"] = sorted(m.keys()) if m is not None else []
            out["terrain"]["terrain_link"] = type(f.get("Terrain", getlink=True)).__name__
    except Exception as e:  # noqa: BLE001
        out["terrain"]["probe_error"] = repr(e)
    out["areas"] = {}
    for n, a in inv.get("areas", {}).items():
        at = a["attributes"]
        out["areas"][n] = {k: a.get(k) for k in ("cells_total", "cells_active", "faces", "face_points",
                                                  "profile_points_mean", "profile_points_max",
                                                  "long_faces_gt_1000", "face_length_max",
                                                  "classification_groups")}
        out["areas"][n]["flags"] = {k: at.get(k) for k in ("Composite LC", "Multiple Face Mann n",
                                                           "Face Profile Tolerance", "Manning's n")}
    return out


# ----------------------------------------------------------------------------- oracle

class Collector(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.extend(record.getMessage().splitlines())


def step_oracle(c) -> dict:
    from ras_commander import RasMap

    p = paths(c)
    shutil.copy2(p["pristine"], p["g_hdf"])
    real_run = subprocess.run

    def run_with_timeout(*a, **kw):
        if kw.get("timeout") == 1800:
            kw["timeout"] = c["timeout"]
        return real_run(*a, **kw)

    lg = logging.getLogger("ras_commander._landcover_native")
    col = Collector()
    lg.addHandler(col)
    log(c, "recompute_property_tables (7.0.1)")
    t0 = time.perf_counter()
    try:
        with patch.object(subprocess, "run", run_with_timeout):
            RasMap.recompute_property_tables(p["prj"], p["g_text"], hecras_version=VERSION)
    finally:
        lg.removeHandler(col)
    wall = time.perf_counter() - t0
    shutil.copy2(p["g_hdf"], p["oracle"])
    rec = {"case": c["id"], "step": "oracle", "wall_s": round(wall, 2), "oracle": str(p["oracle"]),
           "oracle_sha256": sha256(p["oracle"]),
           "native_stage_lines": [ln for ln in col.lines if "sec" in ln][:200]}
    cap = capture(p["oracle"], [])
    rec["datasets"] = {a: {k: v["sha256"] for k, v in r["datasets"].items()} for a, r in cap["areas"].items()}
    rec["areas"] = {a: {k: v for k, v in r.items() if k != "datasets"} for a, r in cap["areas"].items()}
    rec["file_version"] = cap["file_version"]
    # A Mapper recompute on a pre-7.0.1 geometry HDF can return without recomputing (LWI ELC:
    # file still "HEC-RAS 6.5", no face profiles, no stage timings) while its old tables pass
    # ras-commander's non-empty check. Such a file is not a 7.0.1 oracle.
    if not str(cap["file_version"]).startswith("HEC-RAS 7.0.1") or not rec["native_stage_lines"]:
        raise RuntimeError(f"not a native 7.0.1 oracle: File Version {cap['file_version']!r}, "
                           f"{len(rec['native_stage_lines'])} native stage lines")
    log(c, f"oracle done {wall:.1f} s")
    return rec


# ----------------------------------------------------------------------------- rust

def ordered(bits: np.ndarray) -> np.ndarray:
    b = bits.astype(np.int64)
    return np.where(b < 0, np.int64(-2**31) - b, b)


def compare_bundle(bundle: Path, oracle: Path) -> dict:
    man = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    out: dict = {}
    with h5py.File(oracle, "r") as f:
        for e in man["datasets"]:
            key = f"{e['area']}/{e['dataset']}"
            path = f"Geometry/2D Flow Areas/{e['area']}/{e['dataset']}"
            rust = np.fromfile(bundle / e["file"], dtype=e["dtype"]).reshape(e["shape"])
            if path not in f:
                out[key] = {"stage": e["stage"], "native": "absent"}
                continue
            nat = f[path][()]
            r = {"stage": e["stage"], "shape_rust": list(rust.shape), "shape_native": list(nat.shape)}
            if rust.size != nat.size:
                r["status"] = "shape_mismatch"
                out[key] = r
                continue
            nat = nat.astype(rust.dtype, copy=False).reshape(rust.shape)
            rb = rust.view(np.uint32 if rust.dtype.kind == "f" else rust.dtype)
            nb = np.ascontiguousarray(nat).view(rb.dtype)
            diff = rb != nb
            rows = diff.reshape(diff.shape[0], -1).any(axis=1) if diff.ndim > 1 else diff
            r["elements"] = int(rust.size)
            r["mismatched_elements"] = int(diff.sum())
            r["mismatched_rows"] = int(rows.sum())
            if rust.dtype.kind == "f" and diff.any():
                ulp = np.abs(ordered(rb.view(np.int32)) - ordered(nb.view(np.int32)))
                r["max_ulp"] = int(ulp.max())
                r["within_1_ulp"] = int(((ulp <= 1) & diff).sum())
            elif rust.dtype.kind == "f":
                r["max_ulp"] = 0
            if diff.any():
                idx = np.flatnonzero(rows)[:10].tolist()
                r["first_mismatched_rows"] = idx
                r["examples"] = [{"row": i, "rust": rust[i].tolist(), "native": nat[i].tolist()} for i in idx[:3]]
            r["status"] = "bitwise" if not diff.any() else "differs"
            out[key] = r
    return out


def run_cli(args: list[str], log_path: Path) -> dict:
    t0 = time.perf_counter()
    r = subprocess.run([str(CLI), *args], capture_output=True, text=True, encoding="utf-8", errors="replace")
    wall = time.perf_counter() - t0
    log_path.write_text(f"$ {CLI} {' '.join(args)}\nrc={r.returncode}\n--- stderr\n{r.stderr}\n", encoding="utf-8")
    return {"rc": r.returncode, "wall_s": round(wall, 2), "stderr_tail": r.stderr[-4000:]}


def parity_summary(report: dict) -> dict:
    """Condense the `all --compare` report: per area and stage, compared/bitwise/max ulp."""
    out = {}
    for a in report.get("areas", []):
        par = a.get("parity", {})
        s1 = par.get("stage1", {})
        out[a["area"]] = {"faces": a.get("faces"), "cells": a.get("cells"),
                          "stage1": s1, "stage2_cell_n": par.get("stage2_cell_n"),
                          "stage3": par.get("stage3"), "stage4": par.get("stage4"),
                          "seconds": a.get("seconds")}
    return out


def native_vs_native(a: Path, b: Path) -> dict:
    """Tracked datasets that differ between two native producers of the same geometry."""
    ca, cb = capture(a, []), capture(b, [])
    out = {}
    for area, ra in ca["areas"].items():
        rb = cb["areas"].get(area, {"datasets": {}})
        out[area] = {"differ": sorted(k for k, v in ra["datasets"].items()
                                      if rb["datasets"].get(k, {}).get("sha256") != v["sha256"]),
                     "only_in_first": sorted(set(ra["datasets"]) - set(rb["datasets"])),
                     "only_in_second": sorted(set(rb["datasets"]) - set(ra["datasets"]))}
    return out


def step_rust(c) -> dict:
    """Rust against each native producer present: the Mapper recompute (``oracle``) and the
    plan-compute geometry preprocess that converted the model to 7.0.1 (``pc``; for a model
    delivered in 7.0.1 this is the delivered HDF)."""
    p = paths(c)
    rec: dict = {"case": c["id"], "step": "rust", "binary": str(CLI), "binary_sha256": sha256(CLI),
                 "variants": {}, "producers": {}}
    pc = p["proj"] / f"{p['name']}.pc.hdf"
    shutil.copy2(p["pristine"], pc)
    producers = []
    if done(c, "oracle").exists() and p["oracle"].exists():
        producers.append(("mapper", p["oracle"]))
    prep = json.loads(done(c, "prep").read_text(encoding="utf-8"))
    if prep.get("converted", True) or c["delivered"] == VERSION:
        producers.append(("pc", pc))  # a pre-7.0.1 delivered HDF holds no 7.0.1 tables
        if producers[0][0] == "mapper":
            rec["native_mapper_vs_pc"] = native_vs_native(p["oracle"], pc)
    else:
        pc.unlink()
    if not producers:
        raise RuntimeError("no native 7.0.1 producer: Mapper oracle failed and the model was not converted")
    rec["producers"] = {k: str(v) for k, v in producers}
    for prod, oracle in producers:
        rec["variants"].update(run_variants(c, p, prod, oracle))
    return rec


def run_variants(c, p, prod: str, oracle: Path) -> dict:
    out = {}
    variants = c["variants"] or SMALL_VARIANTS
    for v in variants:
        name = f"{prod}/{v['name']}"
        d = p["ws"] / step_file("rust") / prod / v["name"]
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
        args = ["all", str(oracle), "--compare", "--report", str(d / "report.json"), "--threads", "8",
                "--sort", v["sort"]]
        if v.get("mode") == "corrected":
            # The former corrected mode: both Stage 2 corrections (D-4, D-5) and root units.
            args += ["--correct-composite-mask", "--units", "root"]
        if v.get("units"):
            args += ["--units", v["units"]]
        if v.get("primary") or v.get("mode") == "corrected":
            args += ["--out", str(d / "bundle")]
        log(c, f"rust variant {name}: {' '.join(args[2:])}")
        res = run_cli(args, d / "cli.log")
        vr = {"args": args, "producer": prod, "primary": bool(v.get("primary")), **res}
        if (d / "report.json").exists():
            report = json.loads((d / "report.json").read_text(encoding="utf-8"))
            vr["parity"] = parity_summary(report)
            vr["total_seconds"] = report.get("total_seconds")
        if (d / "bundle" / "manifest.json").exists():
            vr["bundle_compare"] = compare_bundle(d / "bundle", oracle)
            shutil.rmtree(d / "bundle")  # keep disk use low; the comparison is recorded
        out[name] = vr
        log(c, f"rust variant {name} rc={res['rc']} wall={res['wall_s']} s")
    return out


STEPS = {"prep": step_prep, "oracle": step_oracle, "rust": step_rust}


def run_case(cid: str, steps: list[str], force: set[str]) -> None:
    c = CASES[cid]
    stage_case(c)
    for s in steps:
        m = done(c, s)
        if m.exists() and s not in force:
            continue
        if s != "prep" and not done(c, "prep").exists():
            log(c, f"skip {s}: prep not done")
            return
        if s == "rust" and not done(c, "oracle").exists() and not (ws(c) / "oracle.error.json").exists():
            log(c, "skip rust: oracle not attempted")
            return
        try:
            rec = STEPS[s](c)
            rec["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
            write_json(m, rec)
            err = ws(c) / f"{step_file(s)}.error.json"
            if err.exists():
                err.unlink()
        except Exception as e:  # noqa: BLE001
            write_json(ws(c) / f"{step_file(s)}.error.json", {"case": cid, "step": s, "error": repr(e),
                                                    "traceback": traceback.format_exc(),
                                                    "at": time.strftime("%Y-%m-%d %H:%M:%S")})
            log(c, f"FAILED {s}: {e!r}")
            if s != "oracle":  # without a Mapper oracle, Rust still runs against the plan-compute one
                break
    publish(cid)


def publish(cid: str) -> None:
    c = CASES[cid]
    out = {"case": cid, "source": str(c["src"]), "geometry": f"{c['project']}.{c['geom']}"}
    for s in record_names(c):
        for kind in ("done", "error"):
            f = ws(c) / f"{s}.{kind}.json"
            if f.exists():
                out[f"{s.replace('-', '_')}_{kind}"] = json.loads(f.read_text(encoding="utf-8"))
    if "oracle_done" in out:
        out["oracle_done"].pop("datasets", None)
    write_json(EVIDENCE / f"{cid}.json", out)


def record_names(c) -> list[str]:
    """prep, oracle, rust and every tagged Rust run (`rust-<tag>`) present for the case."""
    tags = sorted({f.name.split(".")[0] for f in ws(c).glob("rust-*.json")})
    return ["prep", "oracle", "rust", *tags]


def _frac(a, b) -> str:
    return f"{a}/{b}" if a is not None else "—"


def summarize_variant(v: dict) -> dict:
    """Per stage: (bitwise, compared, max ulp) summed over areas; bundle datasets that differ."""
    if v.get("rc") != 0 or "parity" not in v:
        return {"rc": v.get("rc"), "error": (v.get("stderr_tail") or "").strip().splitlines()[-1:]}
    s = {"s1_faces": [0, 0, 0], "s1_facepoints": [0, 0], "s2_cell_n": [0, 0, 0], "s3_faces": [0, 0, 0],
         "s4_cells": [0, 0, 0], "areas": len(v["parity"])}
    for a in v["parity"].values():
        s1, s2, s3, s4 = a["stage1"], a["stage2_cell_n"], a["stage3"], a["stage4"]
        s["s1_faces"][0] += s1["bitwise_faces_all"]; s["s1_faces"][1] += s1["faces"]
        s["s1_faces"][2] = max(s["s1_faces"][2], s1["max_station_ulp"], s1["max_elevation_ulp"])
        s["s1_facepoints"][0] += s1["facepoints_elevation_bitwise"]; s["s1_facepoints"][1] += s1["facepoints_elevation_total"]
        if "values" in s2:
            s["s2_cell_n"][0] += s2["bitwise"]; s["s2_cell_n"][1] += s2["values"]
            s["s2_cell_n"][2] = max(s["s2_cell_n"][2], s2["max_ulp"])
        s["s3_faces"][0] += s3.get("faces_bitwise", 0); s["s3_faces"][1] += s3.get("faces", 0)
        s["s3_faces"][2] = max(s["s3_faces"][2], s3.get("max_ulp", 0))
        va = s4["volume_all"]
        s["s4_cells"][0] += va["bitwise_cells"]; s["s4_cells"][1] += va["cells"]
        s["s4_cells"][2] = max(s["s4_cells"][2], va["max_ulp"], s4["surface_area"]["max_ulp"],
                               s4["minimum_elevation_all"]["max_ulp"])
    bc = v.get("bundle_compare")
    if bc is not None:
        s["bundle_datasets"] = len(bc)
        s["bundle_differs"] = {k: {kk: x.get(kk) for kk in ("stage", "status", "mismatched_rows", "max_ulp")}
                               for k, x in bc.items() if x.get("status") != "bitwise"}
    s["all_bitwise"] = (s["s1_faces"][0] == s["s1_faces"][1] and s["s1_facepoints"][0] == s["s1_facepoints"][1]
                        and s["s2_cell_n"][0] == s["s2_cell_n"][1] and s["s3_faces"][0] == s["s3_faces"][1]
                        and s["s4_cells"][0] == s["s4_cells"][1] and not s.get("bundle_differs"))
    return s


def summary() -> dict:
    out = {}
    for k, c in CASES.items():
        if not ws(c).exists():
            continue
        names = record_names(c)
        r: dict = {"steps": {s: ("done" if (ws(c) / f"{s}.done.json").exists() else
                                 "error" if (ws(c) / f"{s}.error.json").exists() else "pending") for s in names}}
        for s in names:
            e = ws(c) / f"{s}.error.json"
            if e.exists():
                r[f"{s}_error"] = json.loads(e.read_text(encoding="utf-8"))["error"][:500]
        if done(c, "prep").exists():
            pr = json.loads(done(c, "prep").read_text(encoding="utf-8"))
            inv = pr.get("pristine_inventory", {})
            r["plan"] = pr.get("plan"); r["plans_sharing_geometry"] = pr.get("plans_sharing_geometry")
            r["delivered_version"] = (pr.get("delivered_inventory") or {}).get("file_version")
            r["units"] = inv.get("units"); r["cells"] = inv.get("total_cells"); r["faces"] = inv.get("total_faces")
            r["areas"] = {n: a for n, a in inv.get("areas", {}).items()}
            r["terrain"] = inv.get("terrain"); r["text_features"] = pr.get("text_features")
            gp = pr.get("geometry_preprocessor")
            if gp:
                r["conversion_s"] = gp.get("seconds")
        if done(c, "oracle").exists():
            r["native_wall_s"] = json.loads(done(c, "oracle").read_text(encoding="utf-8"))["wall_s"]
        for run in [n for n in names if n.startswith("rust")]:
            f = ws(c) / f"{run}.done.json"
            if not f.exists():
                continue
            ru = json.loads(f.read_text(encoding="utf-8"))
            key = "variants" if run == "rust" else f"variants_{run[5:]}"
            r[key] = {n: summarize_variant(v) for n, v in ru["variants"].items()}
            r[f"binary_{run}"] = ru.get("binary_sha256", "")[:12]
            prim = next((v for v in ru["variants"].values() if v.get("primary")), None)
            if prim:
                r[f"rust_wall_s_{run}"] = prim.get("wall_s")
            if ru.get("native_mapper_vs_pc") is not None:
                r["native_mapper_vs_pc"] = ru.get("native_mapper_vs_pc")
        out[k] = r
    write_json(EVIDENCE / "summary.json", out)
    for k, r in out.items():
        line = f"{k:18s} {r['steps']}"
        allv = [(f"{key[9:]}:{n}" if key != "variants" else n, s)
                for key in r if key.startswith("variants") for n, s in r[key].items()]
        for n, s in allv:
            if "s1_faces" in s:
                line += (f"\n    {n:13s} S1 {_frac(*s['s1_faces'][:2])} u{s['s1_faces'][2]} fp {_frac(*s['s1_facepoints'])}"
                         f" | S2n {_frac(*s['s2_cell_n'][:2])} | S3 {_frac(*s['s3_faces'][:2])} u{s['s3_faces'][2]}"
                         f" | S4 {_frac(*s['s4_cells'][:2])} u{s['s4_cells'][2]} | bundle diffs "
                         f"{list(s.get('bundle_differs', {}))[:6] if s.get('bundle_differs') else 0}")
            else:
                line += f"\n    {n:13s} rc={s.get('rc')} {s.get('error')}"
        for s in r["steps"]:
            if f"{s}_error" in r:
                line += f"\n    {s} error: {r[f'{s}_error'][:300]}"
        print(line)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("ids", nargs="+")
    r.add_argument("--steps", default="prep,oracle,rust")
    r.add_argument("--force", default="")
    sub.add_parser("list")
    sub.add_parser("summary")
    pb = sub.add_parser("publish")
    pb.add_argument("ids", nargs="*")
    args = ap.parse_args()
    global READ_ONLY
    READ_ONLY = args.cmd in ("list", "summary", "publish")
    if args.cmd == "list":
        for k, c in CASES.items():
            st = [s for s in STEPS if done(c, s).exists()]
            er = [s for s in STEPS if (ws(c) / f"{s}.error.json").exists()]
            print(f"{k:18s} done={st} errors={er}")
    elif args.cmd == "summary":
        summary()
    elif args.cmd == "publish":
        for k in args.ids or [k for k in CASES if ws(CASES[k]).exists()]:
            publish(k)
    else:
        for cid in args.ids:
            if cid not in CASES:
                raise SystemExit(f"unknown case {cid}")
        for cid in args.ids:
            run_case(cid, args.steps.split(","), set(filter(None, args.force.split(","))))


if __name__ == "__main__":
    main()
