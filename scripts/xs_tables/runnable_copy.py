"""Make a project copy runnable when its DSS boundary data is missing.

The retained West Fork Calcasieu projects reference
``Delta_2020_HMS_Results.dss``, which the archive does not hold, so their
unsteady plan cannot run as authored. For a write-back check only the 1D
tables matter, and the native and engine copies must receive identical
inputs. This script edits a copy (never the source) through RAS Commander:

* every DSS-linked hydrograph of the plan's unsteady file becomes a constant
  inline hydrograph (``RasUnsteady.set_boundary_inline_hydrograph``);
* the simulation window is shortened (``RasPlan.update_simulation_date``).

It refuses to run on a folder that does not exist or on any drive other
than D: and I:. A JSON receipt lists every change.

Usage (with a RAS Commander environment)::

    python scripts/xs_tables/runnable_copy.py PROJECT_DIR PLAN RECEIPT.json \
        [--hours 24] [--flow 50] [--lateral 2]
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timedelta
from pathlib import Path

import pandas as pd

TYPES = {
    "Flow Hydrograph": "Flow Hydrograph",
    "Lateral Inflow Hydrograph": "Lateral Inflow Hydrograph",
    "Uniform Lateral Inflow Hydrograph": "Uniform Lateral Inflow Hydrograph",
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("project", type=Path)
    ap.add_argument("plan")
    ap.add_argument("receipt", type=Path)
    ap.add_argument("--version", default="7.0.2")
    ap.add_argument("--hours", type=int, default=24)
    ap.add_argument("--flow", type=float, default=50.0, help="upstream flow hydrographs, cfs")
    ap.add_argument("--lateral", type=float, default=2.0, help="lateral inflows, cfs")
    args = ap.parse_args()
    if args.project.resolve().drive.upper() not in ("D:", "I:"):
        raise SystemExit("edit project copies on D: or I: only")
    if not args.project.is_dir():
        raise SystemExit(f"{args.project} is not a folder")

    from ras_commander import RasPlan, RasUnsteady, init_ras_project

    ras = init_ras_project(args.project, args.version)
    plan = ras.plan_df[ras.plan_df["plan_number"] == args.plan].iloc[0]
    unsteady = str(plan["unsteady_number"]).zfill(2)
    unsteady_path = args.project / f"{ras.project_name}.u{unsteady}"
    bcs = ras.boundaries_df[ras.boundaries_df["unsteady_number"] == unsteady]
    changed, skipped = [], []
    hours = list(range(args.hours + 1))
    for _, bc in bcs.iterrows():
        if str(bc.get("Use DSS")) != "True":
            skipped.append({"type": bc["bc_type"], "reason": "not DSS"})
            continue
        bc_type = TYPES.get(bc["bc_type"])
        if bc_type is None:
            raise SystemExit(f"unsupported DSS boundary type {bc['bc_type']}")
        # For 1D boundaries `boundaries_df` holds river, reach and station in
        # these three columns.
        river, reach, station = (str(bc[c]).strip() for c in ("river_reach_name", "river_station", "storage_area_name"))
        value = args.flow if bc_type == "Flow Hydrograph" else args.lateral
        ok = RasUnsteady.set_boundary_inline_hydrograph(
            unsteady_path,
            pd.DataFrame({"hour": hours, "value": [value] * len(hours)}),
            bc_type=bc_type,
            river=river,
            reach=reach,
            station=station,
            ras_object=ras,
        )
        if not ok:
            raise SystemExit(f"boundary not updated: {river} {reach} {station} {bc_type}")
        changed.append({"river": river, "reach": reach, "station": station, "type": bc_type, "value": value})
    remaining = unsteady_path.read_text(encoding="utf-8", errors="ignore").count("Use DSS=True")
    if remaining:
        raise SystemExit(f"{remaining} boundaries still read DSS")

    start = datetime.strptime(plan["Simulation Date"].split(",")[0], "%d%b%Y") if "Simulation Date" in plan else None
    if start is None:
        text = (args.project / f"{ras.project_name}.p{args.plan}").read_text(encoding="utf-8", errors="ignore")
        line = next(l for l in text.splitlines() if l.startswith("Simulation Date="))
        date, time = line.split("=", 1)[1].split(",")[:2]
        start = datetime.strptime(f"{date} {time.replace('24:00', '00:00')}", "%d%b%Y %H:%M")
    end = start + timedelta(hours=args.hours)
    RasPlan.update_simulation_date(args.plan, start, end, ras_object=ras)

    receipt = {
        "project": str(args.project),
        "plan": args.plan,
        "unsteady_file": str(unsteady_path),
        "inline_boundaries": len(changed),
        "other_boundaries": len(skipped),
        "flow_cfs": args.flow,
        "lateral_cfs": args.lateral,
        "simulation": [start.isoformat(), end.isoformat()],
        "changed": changed,
    }
    args.receipt.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in receipt.items() if k != "changed"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
