"""Profile HEC-RAS 7.0.1 2D geometry property-table stages across diverse projects.

Uses RAS Commander's public RasMap.recompute_property_tables() API on fresh
disposable copies staged on local NVMe (plus an optional SMB comparison run).
Captures native 4-stage timings, worker startup/teardown overhead, CPU time,
peak RSS, process I/O counters, mesh/terrain workload statistics, and oracle
dataset parity checks.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import re
import shutil
import statistics
import sys
import tempfile
import threading
import time
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
import psutil

sys.path.insert(0, str(Path(__file__).resolve().parent))
from oracle import capture


PHASE_PATTERNS = {
    "stage1_face_profiles_s": re.compile(r"2D Face Profiles Time \(1/4\):\s*(\d+\.\d+)\s*sec"),
    "stage2_mannings_classifications_s": re.compile(r"2D Manning's n layer time \(2/4\):\s*(\d+\.\d+)\s*sec"),
    "stage3_face_tables_s": re.compile(r"2D Face Tables time \(3/4\):\s*(\d+\.\d+)\s*sec"),
    "stage4_cell_tables_s": re.compile(r"2D Cell Tables time \(4/4\):\s*(\d+\.\d+)\s*sec"),
    "total_2d_s": re.compile(r"2D Flow Area '([^']+)' tables complete\s*(\d+\.\d+)\s*sec"),
}


FIXTURES = {
    "weise-701": {
        "source_dir": Path(
            r"a local work folder"
            r"\fixtures-20261022-remaining-native\weise_701_si_5min_v3"
        ),
        "manifest": Path(r"a local work folder"),
        "extra_subdirs": ["Land Classification"],
        "description": "Small SI flume (0.01 m DEM, LandCover, Sediment Bed Material)",
    },
    "ether-hollow-701": {
        "source_dir": Path(
            r"a local work folder"
            r"\fixtures-20261022-remaining-native\ether_hollow_701_created_5min"
        ),
        "manifest": Path(r"a local work folder"),
        "extra_subdirs": ["Terrain"],
        "description": "Medium steep debris-flow terrain, constant Manning's n, dense volume curves",
    },
    "bald-eagle-701": {
        "source_dir": Path(
            r"a local work folder"
            r"\fixtures-20261022-followup-native\bald_eagle_701_observed_computed"
        ),
        "manifest": Path(r"a local work folder"),
        "extra_subdirs": ["Terrain", "Land Classification", "Soils Data"],
        "description": "Medium multi-source terrain (2 TIFFs), LandCover, SCS Infiltration, Imperviousness",
    },
    "cummins-ebfe-701": {
        "source_dir": Path(r"a local work folder"),
        "manifest": Path(r"a local work folder"),
        "extra_subdirs": ["Terrain", "Provisional_NLCD2021"],
        "description": "Large greenfield BLE watershed (194k cells, 895 breaklines, 10 m DEM, NLCD 2021)",
    },
}


class NativeLogCollector(logging.Handler):
    def __init__(self) -> None:
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record: logging.LogRecord) -> None:
        for line in record.getMessage().splitlines():
            self.lines.append(line)


def monitor_children(stop: threading.Event, stats: dict) -> None:
    parent = psutil.Process()
    cpu_user: dict[int, float] = {}
    cpu_sys: dict[int, float] = {}
    io_read: dict[int, int] = {}
    io_write: dict[int, int] = {}
    io_rcount: dict[int, int] = {}
    io_wcount: dict[int, int] = {}
    thread_prev: dict[int, dict[int, float]] = {}

    while not stop.wait(0.05):
        for child in parent.children(recursive=True):
            try:
                ct = child.cpu_times()
                cpu_user[child.pid] = max(cpu_user.get(child.pid, 0.0), ct.user)
                cpu_sys[child.pid] = max(cpu_sys.get(child.pid, 0.0), ct.system)

                ioc = child.io_counters()
                io_read[child.pid] = max(io_read.get(child.pid, 0), ioc.read_bytes)
                io_write[child.pid] = max(io_write.get(child.pid, 0), ioc.write_bytes)
                io_rcount[child.pid] = max(io_rcount.get(child.pid, 0), ioc.read_count)
                io_wcount[child.pid] = max(io_wcount.get(child.pid, 0), ioc.write_count)

                rss = child.memory_info().rss
                stats["peak_rss_bytes"] = max(stats["peak_rss_bytes"], rss)

                prev = thread_prev.setdefault(child.pid, {})
                curr = {t.id: t.user_time + t.system_time for t in child.threads()}
                active = sum(1 for tid, val in curr.items() if tid in prev and val > prev[tid])
                stats["peak_active_threads"] = max(stats["peak_active_threads"], active)
                stats["peak_thread_count"] = max(stats["peak_thread_count"], len(curr))
                thread_prev[child.pid] = curr
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                continue

    stats["cpu_user_s"] = round(sum(cpu_user.values()), 4)
    stats["cpu_system_s"] = round(sum(cpu_sys.values()), 4)
    stats["cpu_total_s"] = round(sum(cpu_user.values()) + sum(cpu_sys.values()), 4)
    stats["io_read_bytes"] = sum(io_read.values())
    stats["io_write_bytes"] = sum(io_write.values())
    stats["io_read_count"] = sum(io_rcount.values())
    stats["io_write_count"] = sum(io_wcount.values())


def inspect_workload(geometry_hdf: Path, stage_dir: Path) -> dict:
    """Compute mesh & terrain workload descriptors from HDF and raster files."""
    info: dict = {"hdf_size_bytes": geometry_hdf.stat().st_size, "areas": {}, "rasters": []}
    with h5py.File(geometry_hdf, "r") as f:
        info["file_version"] = str(f.attrs.get("File Version", b"").decode(errors="ignore")
                                   if isinstance(f.attrs.get("File Version", b""), bytes)
                                   else f.attrs.get("File Version", ""))
        info["units"] = str(f.attrs.get("Units System", b"").decode(errors="ignore")
                            if isinstance(f.attrs.get("Units System", b""), bytes)
                            else f.attrs.get("Units System", ""))
        for aname, g in f["Geometry/2D Flow Areas"].items():
            if not isinstance(g, h5py.Group):
                continue
            total_cells = int(g["Cells Center Coordinate"].shape[0])
            cell_info = g["Cells Volume Elevation Info"][:]
            active_cells = int(np.sum(cell_info[:, 1] > 0))
            cell_vol_rows = int(g["Cells Volume Elevation Values"].shape[0])
            faces = int(g["Faces Cell Indexes"].shape[0])
            face_area_rows = int(g["Faces Area Elevation Values"].shape[0])
            prof_counts = g["Faces Profile Info"][:, 1] if "Faces Profile Info" in g else np.array([])
            prof_pts = int(g["Faces Profile Values"].shape[0]) if "Faces Profile Values" in g else 0
            surface_areas = g["Cells Surface Area"][:]
            active_areas = surface_areas[cell_info[:, 1] > 0]
            info["areas"][aname] = {
                "total_cells": total_cells,
                "active_cells": active_cells,
                "virtual_cells": total_cells - active_cells,
                "faces": faces,
                "face_profile_points_total": prof_pts,
                "face_profile_points_mean": round(float(np.mean(prof_counts)), 2) if prof_counts.size else 0.0,
                "face_profile_points_max": int(np.max(prof_counts)) if prof_counts.size else 0,
                "face_table_rows_total": face_area_rows,
                "face_table_rows_mean": round(face_area_rows / max(faces, 1), 2),
                "cell_table_rows_total": cell_vol_rows,
                "cell_table_rows_mean": round(cell_vol_rows / max(active_cells, 1), 2),
                "cell_area_median": round(float(np.median(active_areas)), 4) if active_areas.size else 0.0,
                "multiple_face_mann_n": bool(g.attrs.get("Multiple Face Mann n", False)),
                "composite_lc": bool(g.attrs.get("Composite LC", False)),
                "has_infiltration": "Infiltration" in g,
                "has_percent_impervious": "Percent Impervious" in g,
                "has_sediment": "Sediment Bed Material" in g,
                "stage4_nominal_subgrid_samples_upper": int(active_cells) * 10000,
            }

    for tif in sorted(stage_dir.rglob("*.tif")):
        info["rasters"].append({
            "relative_path": tif.relative_to(stage_dir).as_posix(),
            "size_mb": round(tif.stat().st_size / 1e6, 3),
        })
    return info


def stage_fixture(fixture_cfg: dict, dest: Path) -> tuple[Path, Path, list[Path], dict]:
    dest.mkdir(parents=True, exist_ok=False)
    manifest = json.loads(fixture_cfg["manifest"].read_text(encoding="utf-8"))
    source = fixture_cfg["source_dir"]
    gname = manifest["file"]
    stem = Path(gname).stem.rsplit(".", 1)[0]
    dependencies = [Path(rel) for rel in manifest["dependencies"]]

    files_to_copy = set(dependencies + [
        Path(gname),
        Path(gname).with_suffix(""),
        Path(stem + ".prj"),
        Path(stem + ".rasmap"),
    ])
    for rel in sorted(files_to_copy):
        src = source / rel
        if src.exists():
            dst = dest / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)

    # Copy companion files in terrain/classification subdirs (.vrt, .tif, .hdf, .prj)
    for subdir_name in fixture_cfg.get("extra_subdirs", []):
        sub_src = source / subdir_name
        if sub_src.is_dir():
            for p in sub_src.iterdir():
                if p.is_file() and p.suffix.lower() in {".vrt", ".tif", ".hdf", ".prj"}:
                    dst = dest / subdir_name / p.name
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    if not dst.exists():
                        shutil.copy2(p, dst)

    # Also copy root-level .vrt or .prj if present
    for p in source.iterdir():
        if p.is_file() and p.suffix.lower() in {".vrt", ".prj"}:
            dst = dest / p.name
            if not dst.exists():
                shutil.copy2(p, dst)

    return dest / (stem + ".prj"), dest / gname, dependencies, manifest


def parse_phases(lines: list[str]) -> dict:
    parsed: dict = {}
    for line in lines:
        for key, pat in PHASE_PATTERNS.items():
            m = pat.search(line)
            if m:
                if key == "total_2d_s":
                    parsed["area_name"] = m.group(1)
                    parsed[key] = float(m.group(2))
                else:
                    parsed[key] = float(m.group(1))
    s1 = parsed.get("stage1_face_profiles_s", 0.0)
    s2 = parsed.get("stage2_mannings_classifications_s", 0.0)
    s3 = parsed.get("stage3_face_tables_s", 0.0)
    s4 = parsed.get("stage4_cell_tables_s", 0.0)
    tot = parsed.get("total_2d_s", 0.0)
    parsed["finalize_and_overhead_inside_2d_s"] = round(max(0.0, tot - (s1 + s2 + s3 + s4)), 4)
    if tot > 0:
        parsed["stage_pct"] = {
            "stage1_face_profiles": round(100.0 * s1 / tot, 2),
            "stage2_mannings_classifications": round(100.0 * s2 / tot, 2),
            "stage3_face_tables": round(100.0 * s3 / tot, 2),
            "stage4_cell_tables": round(100.0 * s4 / tot, 2),
            "finalize_overhead": round(100.0 * parsed["finalize_and_overhead_inside_2d_s"] / tot, 2),
        }
    return parsed


def run_one(
    fixture_name: str,
    fixture_cfg: dict,
    run_dir: Path,
    version: str,
    worker_limit: int,
    storage_label: str,
) -> tuple[dict, dict]:
    from ras_commander import RasMap, _native_worker_environment

    prj_path, geom_hdf, deps, expected = stage_fixture(fixture_cfg, run_dir)
    workload = inspect_workload(geom_hdf, run_dir)
    before = capture(geom_hdf, deps)
    if before["file_sha256"] != expected["file_sha256"]:
        raise RuntimeError(f"{fixture_name}: staged input hash mismatch vs oracle")

    orig_worker_env = _native_worker_environment.worker_environment

    def custom_env(_default: int | None):
        return orig_worker_env(worker_limit)

    table_logger = logging.getLogger("ras_commander._landcover_native")
    collector = NativeLogCollector()
    prev_handlers = table_logger.handlers[:]
    prev_prop = table_logger.propagate
    table_logger.handlers = [collector]
    table_logger.propagate = False

    stop = threading.Event()
    stats = {
        "peak_rss_bytes": 0,
        "peak_active_threads": 0,
        "peak_thread_count": 0,
    }
    mon = threading.Thread(target=monitor_children, args=(stop, stats), daemon=True)
    mon.start()
    t0 = time.perf_counter()
    try:
        with patch.object(_native_worker_environment, "worker_environment", custom_env):
            RasMap.recompute_property_tables(
                prj_path,
                geom_hdf.with_suffix(""),
                hecras_version=version,
            )
        wall_s = time.perf_counter() - t0
    finally:
        stop.set()
        mon.join()
        table_logger.handlers = prev_handlers
        table_logger.propagate = prev_prop

    after = capture(geom_hdf, deps)
    phases = parse_phases(collector.lines)
    if "total_2d_s" not in phases:
        raise RuntimeError(f"{fixture_name}: missing native phase timings in log:\n" + "\n".join(collector.lines))

    changed = {}
    for area, old in before["areas"].items():
        left = old["datasets"]
        right = after["areas"][area]["datasets"]
        diffs = sorted(k for k in left.keys() | right.keys() if left.get(k) != right.get(k))
        if diffs:
            changed[area] = diffs

    run_record = {
        "fixture": fixture_name,
        "storage": storage_label,
        "worker_limit": worker_limit,
        "wall_seconds": round(wall_s, 4),
        "startup_teardown_seconds": round(max(0.0, wall_s - phases["total_2d_s"]), 4),
        "phases": phases,
        "process_metrics": {
            "cpu_user_s": stats["cpu_user_s"],
            "cpu_system_s": stats["cpu_system_s"],
            "cpu_total_s": stats["cpu_total_s"],
            "effective_cpu_utilization": round(stats["cpu_total_s"] / max(wall_s, 1e-6), 3),
            "peak_rss_mb": round(stats["peak_rss_bytes"] / (1024 * 1024), 2),
            "peak_active_threads": stats["peak_active_threads"],
            "peak_thread_count": stats["peak_thread_count"],
            "io_read_mb": round(stats["io_read_bytes"] / (1024 * 1024), 2),
            "io_write_mb": round(stats["io_write_bytes"] / (1024 * 1024), 2),
            "io_read_count": stats["io_read_count"],
            "io_write_count": stats["io_write_count"],
        },
        "changed_datasets_vs_oracle": changed,
        "result_hdf_sha256": after["file_sha256"],
        "raw_native_lines": [ln for ln in collector.lines if "sec" in ln or "HDF.PInvoke" in ln],
    }
    return run_record, workload


def summarize_group(runs: list[dict], workload: dict) -> dict:
    def med(fn):
        return round(statistics.median([fn(r) for r in runs]), 4)

    def rng(fn):
        vals = [fn(r) for r in runs]
        return [round(min(vals), 4), round(max(vals), 4)]

    s1 = med(lambda r: r["phases"].get("stage1_face_profiles_s", 0.0))
    s2 = med(lambda r: r["phases"].get("stage2_mannings_classifications_s", 0.0))
    s3 = med(lambda r: r["phases"].get("stage3_face_tables_s", 0.0))
    s4 = med(lambda r: r["phases"].get("stage4_cell_tables_s", 0.0))
    fin = med(lambda r: r["phases"].get("finalize_and_overhead_inside_2d_s", 0.0))
    tot = med(lambda r: r["phases"]["total_2d_s"])
    wall = med(lambda r: r["wall_seconds"])
    startup = med(lambda r: r["startup_teardown_seconds"])

    area = next(iter(workload["areas"].values()))
    return {
        "n_runs": len(runs),
        "median_wall_s": wall,
        "wall_range_s": rng(lambda r: r["wall_seconds"]),
        "median_startup_teardown_s": startup,
        "median_total_2d_s": tot,
        "total_2d_range_s": rng(lambda r: r["phases"]["total_2d_s"]),
        "median_stages_s": {
            "stage1_face_profiles": s1,
            "stage2_mannings_classifications": s2,
            "stage3_face_tables": s3,
            "stage4_cell_tables": s4,
            "finalize_overhead": fin,
        },
        "median_stages_pct_of_2d": {
            "stage1_face_profiles": round(100.0 * s1 / tot, 2) if tot else 0.0,
            "stage2_mannings_classifications": round(100.0 * s2 / tot, 2) if tot else 0.0,
            "stage3_face_tables": round(100.0 * s3 / tot, 2) if tot else 0.0,
            "stage4_cell_tables": round(100.0 * s4 / tot, 2) if tot else 0.0,
            "finalize_overhead": round(100.0 * fin / tot, 2) if tot else 0.0,
        },
        "throughput_at_median": {
            "faces_per_s_stage1": round(area["faces"] / s1, 1) if s1 > 0 else None,
            "profile_pts_per_s_stage1": round(area["face_profile_points_total"] / s1, 1) if s1 > 0 else None,
            "faces_per_s_stage3": round(area["faces"] / s3, 1) if s3 > 0 else None,
            "active_cells_per_s_stage4": round(area["active_cells"] / s4, 1) if s4 > 0 else None,
            "active_cells_per_s_total_2d": round(area["active_cells"] / tot, 1) if tot > 0 else None,
        },
        "median_cpu_total_s": med(lambda r: r["process_metrics"]["cpu_total_s"]),
        "median_peak_rss_mb": med(lambda r: r["process_metrics"]["peak_rss_mb"]),
        "median_io_read_mb": med(lambda r: r["process_metrics"]["io_read_mb"]),
        "median_io_write_mb": med(lambda r: r["process_metrics"]["io_write_mb"]),
        "all_runs_matched_oracle": all(not r["changed_datasets_vs_oracle"] for r in runs),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", default="7.0.1")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(r"a local work folder"),
    )
    parser.add_argument("--fixtures", nargs="+", default=list(FIXTURES.keys()))
    parser.add_argument("--include-smb-compare", action="store_true", default=True)
    args = parser.parse_args()

    local_root = Path(tempfile.mkdtemp(prefix="ras_stage_prof_"))
    smb_root = Path(r"a local work folder") / f"smb_stage_prof_{int(time.time())}"

    report: dict = {
        "schema": "ras-preprocess-stage-profile/v1",
        "hecras_version": args.version,
        "host_logical_cpus": os.cpu_count(),
        "local_staging_drive": str(local_root.anchor),
        "generated_at_epoch": time.time(),
        "fixtures": {},
        "smb_comparison": None,
        "worker4_comparison": {},
    }

    try:
        for fname in args.fixtures:
            cfg = FIXTURES[fname]
            runs = []
            workload = None
            print(f"\n=== Profiling {fname} ({args.repeats} repeats, local NVMe, workers=1) ===", flush=True)
            for idx in range(1, args.repeats + 1):
                rdir = local_root / f"{fname}_r{idx}"
                rec, wl = run_one(fname, cfg, rdir, args.version, worker_limit=1, storage_label="local_nvme")
                workload = wl
                runs.append(rec)
                p = rec["phases"]
                pm = rec["process_metrics"]
                print(
                    f"  r{idx}: wall={rec['wall_seconds']:.2f}s 2D={p['total_2d_s']:.2f}s | "
                    f"S1={p.get('stage1_face_profiles_s',0):.2f}s "
                    f"S2={p.get('stage2_mannings_classifications_s',0):.2f}s "
                    f"S3={p.get('stage3_face_tables_s',0):.2f}s "
                    f"S4={p.get('stage4_cell_tables_s',0):.2f}s | "
                    f"cpu={pm['cpu_total_s']:.2f}s rss={pm['peak_rss_mb']:.0f}MB "
                    f"read={pm['io_read_mb']:.1f}MB write={pm['io_write_mb']:.1f}MB "
                    f"diffs={rec['changed_datasets_vs_oracle']}",
                    flush=True,
                )
                shutil.rmtree(rdir, ignore_errors=True)

            report["fixtures"][fname] = {
                "description": cfg["description"],
                "workload": workload,
                "summary_w1_local": summarize_group(runs, workload),
                "runs_w1_local": runs,
            }

            # Also test 4-worker scaling on local NVMe for bald-eagle-701 and cummins-ebfe-701
            if fname in {"bald-eagle-701", "cummins-ebfe-701"}:
                print(f"  -- 4-worker local NVMe check on {fname} --", flush=True)
                rdir = local_root / f"{fname}_w4"
                rec4, _ = run_one(fname, cfg, rdir, args.version, worker_limit=4, storage_label="local_nvme")
                report["worker4_comparison"][fname] = rec4
                p = rec4["phases"]
                pm = rec4["process_metrics"]
                print(
                    f"  w4: wall={rec4['wall_seconds']:.2f}s 2D={p['total_2d_s']:.2f}s | "
                    f"S1={p.get('stage1_face_profiles_s',0):.2f}s "
                    f"S2={p.get('stage2_mannings_classifications_s',0):.2f}s "
                    f"S3={p.get('stage3_face_tables_s',0):.2f}s "
                    f"S4={p.get('stage4_cell_tables_s',0):.2f}s | "
                    f"cpu={pm['cpu_total_s']:.2f}s diffs={rec4['changed_datasets_vs_oracle']}",
                    flush=True,
                )
                shutil.rmtree(rdir, ignore_errors=True)

        if args.include_smb_compare and "bald-eagle-701" in args.fixtures:
            print("\n=== SMB storage comparison on bald-eagle-701 (network share, workers=1) ===", flush=True)
            smb_root.mkdir(parents=True, exist_ok=True)
            rec_smb, _ = run_one(
                "bald-eagle-701",
                FIXTURES["bald-eagle-701"],
                smb_root / "bald-eagle-smb",
                args.version,
                worker_limit=1,
                storage_label="smb_h_drive",
            )
            report["smb_comparison"] = rec_smb
            p = rec_smb["phases"]
            print(
                f"  smb: wall={rec_smb['wall_seconds']:.2f}s 2D={p['total_2d_s']:.2f}s | "
                f"S1={p.get('stage1_face_profiles_s',0):.2f}s "
                f"S2={p.get('stage2_mannings_classifications_s',0):.2f}s "
                f"S3={p.get('stage3_face_tables_s',0):.2f}s "
                f"S4={p.get('stage4_cell_tables_s',0):.2f}s",
                flush=True,
            )
    finally:
        shutil.rmtree(local_root, ignore_errors=True)
        shutil.rmtree(smb_root, ignore_errors=True)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote profile report to {args.output}", flush=True)


if __name__ == "__main__":
    main()
