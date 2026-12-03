"""Replay the producer path of the archived weise-701 geometry HDF (plan compute).

The archived ``weise-701`` ``Weise.g08.hdf`` was written by a 7.0.1 *plan compute*
("Computing 2D Flow Area '2DArea' tables: Property tables do not exist") started from the
RAS Commander ``Weise_2D`` example with the fixture's ``source_before_compute`` text
files. This script rebuilds that starting state in disposable copies, runs
``RasPreprocess.preprocess_plan(require_linux_solver_ready=False)`` (geometry, event
conditions, then stop before the unsteady solve), and compares the resulting geometry
HDF with the archive and with the ``RasMap.recompute_property_tables`` outputs from
``weise_fresh_recompute.py``.

HEC-RAS runs only through RAS Commander. Outputs stay under ``--root``.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from oracle import capture  # noqa: E402
from weise_fresh_recompute import diff_records, first_profile_difference, records  # noqa: E402

REPO = HERE.parent
ARCHIVE = Path(r"a local work folder")  # moved from a local work folder, 2026-11-28
EXAMPLE = Path(r"a local work folder")
FIXTURE = Path(
    r"a local work folder"
    r"\fixtures-20261022-remaining-native\weise_701_si_5min_v3"
)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--runs", type=int, default=2)
    # Local work root (HEC-RAS runs here). The 2026-11-23 runs are archived (read only) at ARCHIVE.
    ap.add_argument("--root", type=Path, default=Path(r"a local work folder"))
    ap.add_argument("--evidence", type=Path, default=REPO / "evidence" / "weise-701-plan-compute-replay.json")
    args = ap.parse_args()

    from ras_commander import RasPreprocess, RasPrj, RasUtils, init_ras_project

    archive = FIXTURE / "Weise.g08.hdf"
    arch = capture(archive)
    mapper1 = args.root / "mapper-1" / "Weise.g08.hdf"
    if not mapper1.exists():
        mapper1 = ARCHIVE / "mapper-1" / "Weise.g08.hdf"
    mapper_cap = capture(mapper1) if mapper1.exists() else None
    ev = {"archive": str(archive), "producer": "plan-compute via RasPreprocess.preprocess_plan",
          "hecras_version": "7.0.1", "runs": []}
    caps = []
    for i in range(1, args.runs + 1):
        run = args.root / f"plancompute-{i}"
        if run.exists():
            raise FileExistsError(run)
        shutil.copytree(EXAMPLE, run, ignore=RasUtils.ignore_windows_reserved)
        for src in (FIXTURE / "source_before_compute").iterdir():
            shutil.copy2(src, run / src.name)
        rp = RasPrj()
        init_ras_project(run, "7.0.1", ras_object=rp, hide_intro=True)
        t0 = time.perf_counter()
        res = RasPreprocess.preprocess_plan("01", ras_object=rp, require_linux_solver_ready=False)
        wall = time.perf_counter() - t0
        g = run / "Weise.g08.hdf"
        cap = capture(g)
        caps.append(cap)
        rec = {"run": i, "dir": str(run), "success": bool(res), "error": getattr(res, "error", None),
               "wall_s": round(wall, 2), "g08_sha256": cap["file_sha256"],
               "vs_archive": diff_records(records(arch), records(cap)),
               "vs_mapper_1": diff_records(records(mapper_cap), records(cap)) if mapper_cap else None}
        bco = run / "Weise.bco01"
        if bco.exists():
            rec["bco_geometry_lines"] = [l for l in bco.read_text(errors="replace").splitlines()
                                         if "2D Flow Area" in l or "tables" in l.lower()][:10]
        ev["runs"].append(rec)
    if len(caps) > 1:
        ev["replays_identical"] = not diff_records(records(caps[0]), records(caps[1]))
    if mapper_cap:
        ev["profile_localization_replay1_vs_mapper1"] = first_profile_difference(
            args.root / "plancompute-1" / "Weise.g08.hdf", mapper1)
    args.evidence.write_text(json.dumps(ev, indent=2), encoding="utf-8")
    print(json.dumps(ev, indent=2)[:5000])


if __name__ == "__main__":
    main()
