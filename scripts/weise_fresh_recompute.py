"""Settle the weise-701 archive mismatch with retained fresh native recomputes.

Stages N disposable copies of the archived ``weise-701`` fixture (same staging rules as
``profile_stages.py``), runs ``RasMap.recompute_property_tables(hecras_version="7.0.1")``
on each, keeps every output, and compares the tracked dataset records:

* fresh run vs fresh run (repeatability);
* each fresh run vs the archived HDF (which datasets differ);
* the first differing face profile against the archive (localization).

HEC-RAS is invoked only through the RAS Commander API. Outputs stay under ``--root``
(default `a local work folder`, a local disk; the 2026-11-23 runs are
archived at `a local work folder`); the evidence JSON goes to
``evidence/weise-701-fresh-recompute.json``.

Usage::

    python scripts/weise_fresh_recompute.py [--runs 3] [--root DIR]
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from oracle import capture  # noqa: E402
from profile_stages import FIXTURES, NativeLogCollector, stage_fixture  # noqa: E402

REPO = HERE.parent
AREA = "2DArea"


def records(cap):
    return cap["areas"][AREA]["datasets"]


def diff_records(a, b):
    return sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k))


def first_profile_difference(left: Path, right: Path) -> dict:
    with h5py.File(left, "r") as fa, h5py.File(right, "r") as fb:
        ga, gb = fa[f"Geometry/2D Flow Areas/{AREA}"], fb[f"Geometry/2D Flow Areas/{AREA}"]
        ia, ib = ga["Faces Profile Info"][()], gb["Faces Profile Info"][()]
        va, vb = ga["Faces Profile Values"][()], gb["Faces Profile Values"][()]
        out = {"info_equal": bool(np.array_equal(ia, ib))}
        if not out["info_equal"]:
            return out
        diff_rows = np.flatnonzero(np.any(va.view(np.uint32) != vb.view(np.uint32), axis=1))
        faces = np.searchsorted(ia[:, 0], diff_rows, side="right") - 1
        out.update(
            differing_profile_rows=int(diff_rows.size),
            differing_faces=int(np.unique(faces).size),
            station_rows_differ=int(np.sum(va[diff_rows, 0].view(np.uint32) != vb[diff_rows, 0].view(np.uint32))),
            elevation_rows_differ=int(np.sum(va[diff_rows, 1].view(np.uint32) != vb[diff_rows, 1].view(np.uint32))),
        )
        if diff_rows.size:
            d = np.abs(va[diff_rows].astype(np.float64) - vb[diff_rows].astype(np.float64))
            out["max_abs_station_diff"] = float(d[:, 0].max())
            out["max_abs_elevation_diff"] = float(d[:, 1].max())
            f0 = int(faces[0])
            s, c = ia[f0]
            out["first_face"] = {
                "face": f0,
                "profile_points": int(c),
                "left": va[s:s + c].tolist(),
                "right": vb[s:s + c].tolist(),
            }
            # Where in the profile do differences sit (first / interior / last point)?
            pos = diff_rows - ia[faces, 0]
            last = ia[faces, 1] - 1
            out["position_histogram"] = {
                "first_point": int(np.sum(pos == 0)),
                "last_point": int(np.sum(pos == last)),
                "interior": int(np.sum((pos != 0) & (pos != last))),
            }
            out["differing_face_ids_head"] = np.unique(faces)[:50].tolist()
        return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", type=int, default=3)
    ap.add_argument("--root", type=Path, default=Path(r"a local work folder"))
    ap.add_argument("--evidence", type=Path, default=REPO / "evidence" / "weise-701-fresh-recompute.json")
    args = ap.parse_args()

    from ras_commander import RasMap

    cfg = FIXTURES["weise-701"]
    archive = cfg["source_dir"] / "Weise.g08.hdf"
    manifest = json.loads(cfg["manifest"].read_text(encoding="utf-8"))
    deps = [Path(p) for p in manifest["dependencies"]]
    archive_cap = capture(archive, deps)
    if archive_cap["file_sha256"] != manifest["file_sha256"]:
        raise RuntimeError("archived weise-701 HDF does not match its oracle manifest")

    runs = []
    for i in range(1, args.runs + 1):
        run_dir = args.root / f"mapper-{i}"
        if run_dir.exists():
            raise FileExistsError(f"{run_dir} exists; choose a fresh --root")
        prj, ghdf, deps, _ = stage_fixture(cfg, run_dir)
        before = capture(ghdf, deps)
        if before["file_sha256"] != manifest["file_sha256"]:
            raise RuntimeError(f"run {i}: staged copy differs from the archive")
        log = logging.getLogger("ras_commander._landcover_native")
        col = NativeLogCollector()
        log.addHandler(col)
        t0 = time.perf_counter()
        try:
            RasMap.recompute_property_tables(prj, ghdf.with_suffix(""), hecras_version="7.0.1")
        finally:
            log.removeHandler(col)
        wall = time.perf_counter() - t0
        after = capture(ghdf, deps)
        (run_dir / "native.log").write_text("\n".join(col.lines), encoding="utf-8")
        (run_dir / "oracle.json").write_text(json.dumps(after, indent=2, sort_keys=True), encoding="utf-8")
        runs.append({"run": i, "dir": str(run_dir), "hdf": str(ghdf), "wall_s": round(wall, 3),
                     "file_sha256": after["file_sha256"], "cap": after,
                     "native_log_tail": col.lines[-12:]})

    ev = {
        "fixture": "weise-701",
        "archive": str(archive),
        "archive_sha256": archive_cap["file_sha256"],
        "hecras_version": "7.0.1",
        "api": "ras_commander.RasMap.recompute_property_tables",
        "runs": [{k: v for k, v in r.items() if k != "cap"} for r in runs],
        "pairwise_fresh": {},
        "fresh_vs_archive": {},
    }
    for a in range(len(runs)):
        for b in range(a + 1, len(runs)):
            ev["pairwise_fresh"][f"{a + 1}-{b + 1}"] = diff_records(records(runs[a]["cap"]), records(runs[b]["cap"]))
    for r in runs:
        ev["fresh_vs_archive"][str(r["run"])] = diff_records(records(archive_cap), records(r["cap"]))
    ev["fresh_runs_identical"] = all(not v for v in ev["pairwise_fresh"].values())
    ev["profile_localization_archive_vs_run1"] = first_profile_difference(archive, Path(runs[0]["hdf"]))
    args.evidence.parent.mkdir(parents=True, exist_ok=True)
    args.evidence.write_text(json.dumps(ev, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in ev.items() if k != "runs"}, indent=2)[:6000])


if __name__ == "__main__":
    main()
