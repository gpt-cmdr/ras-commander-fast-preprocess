"""Native HEC-RAS 7.0.1 oracles and stage timings for workstream G (larger eBFE/BLE models).

Every HEC-RAS action goes through RAS Commander:

* ``prep <model>`` converts a staged pre-7.0.1 model: HEC-RAS 7.0.1 rewrites the geometry
  HDF from the authored ``.g##`` via ``GeomPreprocessor.run_geometry_preprocessor``
  (plan-compute producer). The delivered HDF is kept in ``<ws>/delivered``.
* ``run <model> --workers N --repeats K`` restores the pristine 7.0.1 geometry HDF into the
  staged project before each run and calls ``RasMap.recompute_property_tables`` with the
  managed worker limit patched as in ``scripts/native_benchmark.py``. Per-area native stage
  times come from the Mapper log. Host load is sampled during the call
  (``scripts/ebfe_load.py``). After each run every tracked dataset is hashed
  (``scripts/oracle.py``); the first run of a series is kept as the oracle HDF.

The 1,800 s subprocess timeout inside RAS Commander's property-table worker is raised to
``--timeout`` for these larger models by wrapping ``subprocess.run`` for the duration of
the call; nothing else in the call is changed.

Results are appended to ``<ws>/native-runs.jsonl``.

* ``stage <model>`` copies the model's NAS ``source`` (``MODELS``) into ``<ws>/src`` on a local disk,
  without plan result HDFs; then ``prep`` and ``run --keep`` rebuild the pristine and oracle HDFs.
  The a CLB host Cummins 1 m workspace was deleted on 2026-11-28, so it must be re-staged this way
  before the next benchmark. The Tickfaw, Bosque and Amite WA3/WA5 workspaces (formerly under
  `a local work folder`) were archived to ``ARCHIVE`` on 2026-11-28 (SHA-256 verified)
  and are re-staged the same way into the local ``D:`` workspaces below; Bosque and Amite are
  staged from the archived ``src``.

``prep`` and ``run`` refuse a workspace on a network share: HEC-RAS runs only in local trees.

The workspace paths in ``MODELS`` are a CLB host's. ``--workspace DIR`` (or the environment
variable ``FAST_PREPROCESS_WORKSPACE_<MODEL>``, e.g. ``FAST_PREPROCESS_WORKSPACE_CUMMINS1M``)
points a model at a staged copy on another host with the same layout.
"""

from __future__ import annotations

import argparse
import json
import os
import logging
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from unittest.mock import patch

import psutil

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ebfe_load import LoadMonitor, contended, wait_for_quiet  # noqa: E402
from oracle import capture  # noqa: E402
from data_roots import require_local, stage_tree  # noqa: E402

VERSION = "7.0.1"

# Read-only NAS archive of the former a local work folder workspaces (moved 2026-11-28):
# <ARCHIVE>\<model>\{src,pristine,delivered,oracle,native-runs.jsonl}. Never run HEC-RAS in it.
ARCHIVE = Path(r"a local work folder")

MODELS = {
    "cummins1m": {
        "workspace": Path(r"a local work folder"),
        "source": Path(r"a local work folder"),
        "project_dir": "src", "project": "Cummins2D", "geom": "g01", "plan": "01",
        "delivered_version": "7.0.1",
        "dependencies": ["Terrain_1m/Terrain.hdf", "ObservedCN/CompositeLandCover/CompositeLandCover.hdf",
                         "ObservedCN/Infiltration/Infiltration.hdf", "ObservedCN/Soils/Soils.hdf"],
        "large": ["Terrain_1m/Terrain.terrain_1m_usft_repaired.tif"],
    },
    "tickfaw": {
        "workspace": Path(r"a local work folder"),
        "source": Path(os.environ.get("RAS_COMMANDER_EBFE_ROOT", ".")) / "Tickfaw_08070203" / "RAS Model" / "Tickfaw",
        "project_dir": "src", "project": "TickfawRASLSModel", "geom": "g05", "plan": "13",
        "delivered_version": "5.0.3",
        "dependencies": ["Terrain/Terrain_Repaired.hdf"],
        "large": ["Terrain/Terrain_Repaired.WS1_Repaired3.tif", "Land Cover/LandCover.tif"],
    },
    "bosque": {
        "workspace": Path(r"a local work folder"),
        "source": ARCHIVE / "bosque" / "src",
        "project_dir": "src/Bosque1_project", "project": "Bosque1", "geom": "g01", "plan": "02",
        "delivered_version": "6.1",
        "dependencies": ["../Terrain/Terrain.Clone.hdf", "../Landcover/landcover.hdf"],
        "large": ["../Terrain/Terrain.Bosque1.tif", "../Landcover/landcover.tif"],
    },
    "amite-wa5": {
        "workspace": Path(r"a local work folder"),
        "source": ARCHIVE / "amite-wa5" / "src",
        "project_dir": "src", "project": "WA5", "geom": "g01", "plan": "01",
        "delivered_version": "5.0.3",
        "dependencies": ["Terrain/Terrain.hdf"],
        "large": ["Terrain/Terrain.DEM_10ft.tif"],
    },
    "amite-wa3": {
        "workspace": Path(r"a local work folder"),
        "source": ARCHIVE / "amite-wa3" / "src",
        "project_dir": "src", "project": "Amite_WA3", "geom": "g01", "plan": "01",
        "delivered_version": "5.0.1",
        "dependencies": ["Terrain/Terrain.hdf"],
        "large": ["Terrain/Terrain.DEM_10ft.tif"],
    },
}

STAGE = {
    "stage1": re.compile(r"2D Face Profiles Time \(1/4\):\s*(\d+\.\d+)\s*sec"),
    "stage2": re.compile(r"2D Manning's n layer time \(2/4\):\s*(\d+\.\d+)\s*sec"),
    "stage3": re.compile(r"2D Face Tables time \(3/4\):\s*(\d+\.\d+)\s*sec"),
    "stage4": re.compile(r"2D Cell Tables time \(4/4\):\s*(\d+\.\d+)\s*sec"),
}
AREA_DONE = re.compile(r"2D Flow Area '([^']+)' tables complete\s*(\d+\.\d+)\s*sec")


class Collector(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.extend(record.getMessage().splitlines())


def parse_areas(lines: list[str]) -> dict:
    """Per-area stage seconds. Stage lines precede their area's completion line."""
    areas: dict = {}
    pending: dict = {}
    for line in lines:
        for k, pat in STAGE.items():
            m = pat.search(line)
            if m:
                pending[k] = pending.get(k, 0.0) + float(m.group(1))
        m = AREA_DONE.search(line)
        if m:
            rec = dict(pending)
            rec["total_2d"] = float(m.group(2))
            rec["other"] = round(rec["total_2d"] - sum(rec.get(k, 0.0) for k in STAGE), 3)
            areas[m.group(1)] = rec
            pending = {}
    return areas


def workspace(name: str) -> Path:
    """The model's workspace: ``FAST_PREPROCESS_WORKSPACE_<MODEL>`` if set, else the MODELS default."""
    env = os.environ.get("FAST_PREPROCESS_WORKSPACE_" + name.upper().replace("-", "_"))
    return Path(env) if env else MODELS[name]["workspace"]


def paths(name: str) -> dict:
    cfg = MODELS[name]
    ws = workspace(name)
    proj = ws / cfg["project_dir"]
    gname = f"{cfg['project']}.{cfg['geom']}.hdf"
    return {"ws": ws, "proj": proj, "prj": proj / f"{cfg['project']}.prj", "g_hdf": proj / gname,
            "g_text": proj / f"{cfg['project']}.{cfg['geom']}", "gname": gname,
            "pristine": ws / "pristine" / gname, "delivered": ws / "delivered" / gname,
            "oracle_dir": ws / "oracle"}


def large_identity(proj: Path, rels: list[str]) -> dict:
    out = {}
    for r in rels:
        p = (proj / r)
        if p.exists():
            st = p.stat()
            out[r] = {"bytes": st.st_size, "mtime": st.st_mtime}
    return out


def stage(name: str) -> None:
    """Copy the model's NAS source into ``<ws>/src`` (plan result HDFs and backups left out)."""
    cfg = MODELS[name]
    if "source" not in cfg:
        raise SystemExit(f"{name}: no NAS source recorded in MODELS")
    p = paths(name)
    dst = p["ws"] / "src"
    if dst.exists():
        raise FileExistsError(dst)
    rec = stage_tree(cfg["source"], dst, exclude_dirs=["Backup", "backup", "Output", "Results"],
                     exclude_files=["*.p??.hdf", "*.bak"])
    rec.update({"model": name, "step": "stage", "at": time.strftime("%Y-%m-%d %H:%M:%S")})
    with (p["ws"] / "native-runs.jsonl").open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, default=str) + "\n")
    print(json.dumps(rec, indent=2, default=str))


def prep(name: str, max_wait: int) -> None:
    from ras_commander import init_ras_project
    from ras_commander.geom.GeomPreprocessor import GeomPreprocessor

    cfg = MODELS[name]
    p = paths(name)
    require_local(p["ws"], f"{name} workspace")
    if p["pristine"].exists():
        raise FileExistsError(p["pristine"])
    p["delivered"].parent.mkdir(parents=True, exist_ok=True)
    if p["g_hdf"].exists() and not p["delivered"].exists():
        shutil.copy2(p["g_hdf"], p["delivered"])
    receipt: dict = {"model": name, "step": "prep", "hecras_version": VERSION,
                     "delivered_version": cfg["delivered_version"]}
    if cfg["delivered_version"] != VERSION:
        ras = init_ras_project(p["proj"], VERSION)
        plan = cfg["plan"]
        receipt["plan"] = plan
        t0 = time.perf_counter()
        with LoadMonitor() as mon:
            result = GeomPreprocessor.run_geometry_preprocessor(plan, ras_object=ras, max_wait=max_wait)
        receipt["run_geometry_preprocessor"] = {
            "success": bool(result), "repr": repr(result)[:4000],
            "error": getattr(result, "error", None), "seconds": round(time.perf_counter() - t0, 2),
        }
        receipt["load"] = mon.summary()
        if not result:
            print(json.dumps(receipt, indent=2, default=str))
            raise RuntimeError("geometry preprocessor failed")
    p["pristine"].parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(p["g_hdf"], p["pristine"])
    rec = capture(p["pristine"], [])
    receipt["pristine_file_version"] = rec["file_version"]
    receipt["pristine_sha256"] = rec["file_sha256"]
    receipt["pristine_areas"] = {a: {k: v for k, v in r.items() if k != "datasets"} for a, r in rec["areas"].items()}
    with (p["ws"] / "native-runs.jsonl").open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(receipt, default=str) + "\n")
    print(json.dumps(receipt, indent=2, default=str))


def run_once(name: str, workers: int | None, timeout: int, label: str, in_place: bool = False) -> dict:
    from ras_commander import RasMap, _native_worker_environment

    cfg = MODELS[name]
    p = paths(name)
    require_local(p["ws"], f"{name} workspace")
    if not in_place:
        shutil.copy2(p["pristine"], p["g_hdf"])
    elif not p["g_hdf"].exists():
        raise FileNotFoundError(p["g_hdf"])
    deps = [Path(d) for d in cfg["dependencies"]]
    before = capture(p["g_hdf"], deps)
    large_before = large_identity(p["proj"], cfg["large"])

    build = _native_worker_environment.worker_environment
    applied: dict = {}

    def env(_default):
        e = build(workers)
        applied.update({k: v for k, v in e.items() if k.casefold().startswith("complus_threadpool_forc")})
        return e

    real_run = subprocess.run

    def run_with_timeout(*a, **kw):
        if kw.get("timeout") == 1800:
            kw["timeout"] = timeout
        return real_run(*a, **kw)

    log = logging.getLogger("ras_commander._landcover_native")
    col = Collector()
    prev, prop = log.handlers[:], log.propagate
    log.handlers, log.propagate = [col], False
    peak = {"rss": 0}
    t0 = time.perf_counter()
    try:
        with LoadMonitor() as mon, \
                patch.object(_native_worker_environment, "worker_environment", env), \
                patch.object(subprocess, "run", run_with_timeout):
            RasMap.recompute_property_tables(p["prj"], p["g_text"], hecras_version=VERSION)
        wall = time.perf_counter() - t0
    finally:
        log.handlers, log.propagate = prev, prop
    after = capture(p["g_hdf"], deps)
    if before["dependencies"] != after["dependencies"] or large_identity(p["proj"], cfg["large"]) != large_before:
        raise RuntimeError("native pass modified an input dependency")
    areas = parse_areas(col.lines)
    if not areas:
        raise RuntimeError("no native stage timings:\n" + "\n".join(col.lines))
    total_2d = sum(a["total_2d"] for a in areas.values())
    load = mon.summary()
    rec = {
        "model": name, "step": "run", "label": label, "hecras_version": VERSION,
        "input": "previous output in place" if in_place else "pristine copy",
        "input_sha256": before["file_sha256"],
        "worker_limit": workers, "worker_env": applied, "timeout_s": timeout,
        "wall_s": round(wall, 3), "total_2d_s": round(total_2d, 3),
        "startup_teardown_s": round(wall - total_2d, 3),
        "stages_s": {k: round(sum(a.get(k, 0.0) for a in areas.values()), 3) for k in list(STAGE) + ["other"]},
        "areas": areas, "load": load, "contended": contended(load),
        "result_sha256": after["file_sha256"],
        "datasets": {a: {k: v["sha256"] for k, v in r["datasets"].items()} for a, r in after["areas"].items()},
        "changed_vs_pristine": {a: sorted(k for k in r["datasets"]
                                          if before["areas"][a]["datasets"].get(k) != r["datasets"][k])
                                for a, r in after["areas"].items()},
        "native_lines": [ln for ln in col.lines if "sec" in ln][:200],
    }
    return rec


def run(name: str, workers: int | None, repeats: int, timeout: int, keep: bool, label: str,
        in_place: bool = False, gate: dict | None = None, retries: int = 0) -> None:
    p = paths(name)
    out = p["ws"] / "native-runs.jsonl"
    prior = [json.loads(l) for l in out.read_text(encoding="utf-8").splitlines()] if out.exists() else []
    ref = next((r["datasets"] for r in prior if r.get("step") == "run" and r.get("worker_limit") is not None), None)
    for i in range(1, repeats + 1):
        for attempt in range(1, retries + 2):
            g = None
            if gate:  # workstream I: wait for other load to stay low before the timed run
                g = wait_for_quiet(log=lambda m: print(time.strftime("%H:%M:%S"), m, flush=True), **gate)
            rec = run_once(name, workers, timeout, f"{label}-{i}", in_place)
            rec["attempt"] = attempt
            rec["other_load"] = rec["load"]["other_load_cpus"]
            if g is not None:
                rec["quiet_gate"] = g
                # Gated runs: contended only on mean other load above the gate threshold, or a
                # timed-out gate (another HEC process alone does not count).
                rec["contended"] = (rec["other_load"] or 0) > gate["max_other_cpus"] or not g["quiet"]
            if ref is None:
                ref = rec["datasets"]
            rec["equal_to_first_run"] = rec["datasets"] == ref
            rec["differs_from_first_run"] = {a: sorted(k for k in d if ref.get(a, {}).get(k) != d[k])
                                             for a, d in rec["datasets"].items()}
            # Oracles stay in the project folder: the engines resolve layers relative to the HDF.
            dst = p["proj"] / f"{p['gname'][:-4]}.oracle-{label}-1.hdf"
            if keep and i == 1 and attempt == 1:
                rec["kept_as"] = str(dst)
            with out.open("a", encoding="utf-8") as fh:  # record before any large copy
                fh.write(json.dumps(rec, default=str) + "\n")
            if keep and i == 1 and attempt == 1:
                shutil.copy2(p["g_hdf"], dst)
            print(f"{name} {rec['label']} attempt={attempt} workers={workers} wall={rec['wall_s']:.1f}s "
                  f"2D={rec['total_2d_s']:.1f}s stages={rec['stages_s']} other_load={rec['other_load']} "
                  f"hec_others={rec['load']['other_hec_processes_seen']} contended={rec['contended']} "
                  f"equal_first={rec['equal_to_first_run']}", flush=True)
            if not rec["contended"] or (g is not None and not g["quiet"]):
                break  # a timed-out gate is recorded as contended and not retried


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stage")
    s.add_argument("model", choices=MODELS)
    s.add_argument("--workspace", type=Path, default=None, help="override the model's workspace")
    a = sub.add_parser("prep")
    a.add_argument("model", choices=MODELS)
    a.add_argument("--max-wait", type=int, default=7200)
    a.add_argument("--workspace", type=Path, default=None, help="override the model's workspace")
    b = sub.add_parser("run")
    b.add_argument("model", choices=MODELS)
    b.add_argument("--workers", type=int, default=1, help="managed worker limit; 0 = inherited default")
    b.add_argument("--repeats", type=int, default=3)
    b.add_argument("--timeout", type=int, default=7200)
    b.add_argument("--keep", action="store_true", help="keep the first run's HDF as an oracle")
    b.add_argument("--label", default=None)
    b.add_argument("--gate-cpus", type=float, default=None,
                   help="quiet gate: wait before each run until other load < this many CPUs")
    b.add_argument("--gate-hold", type=float, default=120.0)
    b.add_argument("--gate-max-wait", type=float, default=4 * 3600.0)
    b.add_argument("--retries", type=int, default=0, help="repeat a contended run up to N times")
    b.add_argument("--in-place", action="store_true",
                   help="recompute the project's current geometry HDF instead of a pristine copy")
    b.add_argument("--workspace", type=Path, default=None, help="override the model's workspace")
    args = ap.parse_args()
    if args.workspace is not None:
        os.environ["FAST_PREPROCESS_WORKSPACE_" + args.model.upper().replace("-", "_")] = str(args.workspace)
    if args.cmd == "stage":
        stage(args.model)
    elif args.cmd == "prep":
        prep(args.model, args.max_wait)
    else:
        w = None if args.workers == 0 else args.workers
        gate = None if args.gate_cpus is None else {
            "max_other_cpus": args.gate_cpus, "hold_s": args.gate_hold, "max_wait_s": args.gate_max_wait}
        run(args.model, w, args.repeats, args.timeout, args.keep, args.label or f"w{args.workers}",
            args.in_place, gate, args.retries)


if __name__ == "__main__":
    main()
