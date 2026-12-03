r"""Author a Composite LC variant of a J oracle case for the D-4 partition study.

Stages ``<ORACLE_ROOT>/<case>/src`` to ``<work>/src`` (no oracle or plan-compute HDFs), switches
``Composite LC`` on in every 2D area with ``GeomStorage.set_2d_flow_area_settings``, converts the
text geometry with ``GeomPreprocessor.run_geometry_preprocessor(plan)`` on HEC-RAS 7.0.1 (which
computes only the target plan), and keeps the converted HDF as ``<work>/pristine``. Then run
``native_workers.py <case> <work> --geom <g##>`` for the native worker sweep.

Usage:
    python scripts/d4_partition/prep_clc_case.py be-g02 a local work folder --geom g02 --plan 07
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT, require_local, stage_tree  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("work", type=Path)
    ap.add_argument("--project", default="BaldEagleDamBrk")
    ap.add_argument("--geom", required=True)
    ap.add_argument("--plan", required=True)
    ap.add_argument("--version", default="7.0.1")
    a = ap.parse_args()
    from ras_commander import GeomPreprocessor, GeomStorage, init_ras_project

    work = require_local(a.work, "D-4 case folder")
    work.mkdir(parents=True, exist_ok=True)
    stage_tree(ORACLE_ROOT / a.case / "src", work / "src", exclude_files=["*.oracle.hdf", "*.pc.hdf"])
    g_text = work / "src" / f"{a.project}.{a.geom}"
    g_hdf = work / "src" / f"{a.project}.{a.geom}.hdf"
    rec = {"case": a.case, "geom": a.geom, "plan": a.plan, "version": a.version}
    rec["settings_before"] = GeomStorage.get_2d_flow_area_settings(g_text).to_dict("records")
    for name in GeomStorage.get_2d_flow_area_settings(g_text)["name"]:
        GeomStorage.set_2d_flow_area_settings(g_text, name, composite_classification=True)
    rec["settings_after"] = GeomStorage.get_2d_flow_area_settings(g_text).to_dict("records")
    ras = init_ras_project(work / "src", a.version)
    res = GeomPreprocessor.run_geometry_preprocessor(a.plan, ras_object=ras, max_wait=3600)
    rec["geometry_preprocessor"] = {k: getattr(res, k, None) for k in ("error", "error_count", "return_code", "timed_out", "elapsed_seconds")}
    rec["success"] = bool(res)
    (work / "pristine").mkdir(exist_ok=True)
    shutil.copy2(g_hdf, work / "pristine" / g_hdf.name)
    (work / "prep.json").write_text(json.dumps(rec, indent=1, default=str))
    print(json.dumps(rec, default=str)[:2000])


if __name__ == "__main__":
    main()
