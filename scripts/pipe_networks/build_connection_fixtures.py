"""Build native 7.0.2 stage-C pump connection oracles through RAS Commander.

``RasProcess.compute_geometry`` (RAS Mapper ``CompleteGeometry``) does not write
``Geometry/GeomPreprocess``; ``RasGeomPreprocess.exe`` does, during a ``Ras.exe``
geometry preprocess. Each case copies a converted 7.0.2 project to a fresh local folder
twice, keeps only the selected plan, applies a text-geometry edit, and runs
``GeomPreprocessor.run_geometry_preprocessor(geometry_only=True)`` on HEC-RAS 7.0.2. The
fixture receives the first trial's geometry HDF, both logs and a receipt that compares the
two trials' ``GeomPreprocess``, ``Pump Stations`` and pipe datasets. Fixture files are made
read-only. Run one case at a time on local disk.
"""
import argparse
import json
from pathlib import Path
import shutil
import stat
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling helpers under python -I
from build_project_fixture import inventory, matching  # noqa: E402
from convert_to_702 import keep_plan  # noqa: E402

from ras_commander import init_ras_project  # noqa: E402
from ras_commander.geom import GeomPreprocessor  # noqa: E402

DAVIS = ("davis702", "DavisStormSystem", "02", "g02")
BEAVER = ("beaver702", "BeaverLakeSWMMImpor", "01", "g01")
PREFIXES = ("Geometry/GeomPreprocess/", "Geometry/Pump Stations/", "Geometry/Pipe ")

FROM_PIPE = ("Pump Station From=                ,                ,        ,                ,,"
             "Davis [O13-SDS03]               ")
FROM_AREA2 = ("Pump Station From=                ,                ,        ,area2           ,,"
              "                                ")

BEAVER_PUMP = """Pump Station=Beaver Pump     ,802040.5,350220.25,,,,
Pump Station From=                ,                ,        ,US Beaver       ,,
Pump Station To=                ,                ,        ,                ,,Base [DMH-1]
Pump Station Reference=                ,                ,        ,                ,,                                ,
Pump Station Group=Beaver Pump     ,False,5,,5
Pump Station Group Pump=Beaver Pump 1   ,26.6,25
Pump Station Group Pump Centerline= 2
{centerline}
Pump Station Group HQ= 6
       2      70       4      60       6      55       8      50      14      40
      16      25
"""

# Second Davis station: inlet DS Channel, outlet area2, reversed copy of station 1's line.
SECOND_DAVIS = """Pump Station=Pump Station #2 ,6635040.9,1966154.6,,,,
Pump Station From=                ,                ,        ,DS Channel      ,,
Pump Station To=                ,                ,        ,area2           ,,
Pump Station Reference=                ,                ,        ,                ,,                                ,
Pump Station Group=Pump Station #2 ,False,5,,5
Pump Station Group Pump=Pump Station 2 -,26.6,25
Pump Station Group Pump Centerline= 2
 6635056.11112781966267.222012666635025.762217851966042.13426382
Pump Station Group HQ= 6
       2      70       4      60       6      55       8      50      14      40
      16      25
"""

CASES = {
    "c-davis": DAVIS,
    "c-davis-2d-inlet": DAVIS,
    "c-davis-two-pumps": DAVIS,
    "c-beaver-pump": BEAVER,
}


def fixed(value):
    text = f"{value:.6f}".rstrip("0").rstrip(".")
    return text.rjust(16)[:16]


def beaver_centerline(project):
    """Inlet at the US Beaver cell centre nearest node DMH-1 + (65, 60); outlet at DMH-1."""
    import h5py
    import numpy as np

    with h5py.File(project / "BeaverLakeSWMMImpor.g01.hdf", "r") as f:
        names = [n.decode().strip() for n in f["Geometry/Pipe Nodes/Attributes"]["Name"]]
        outlet = f["Geometry/Pipe Nodes/Points"][names.index("DMH-1")]
        centers = f["Geometry/2D Flow Areas/US Beaver/Cells Center Coordinate"][()]
    inlet = centers[np.argmin(np.linalg.norm(centers - outlet - [65, 60], axis=1))]
    return inlet, outlet


def edit_text(project, case, stem, geometry):
    path = project / f"{stem}.{geometry}"
    text = path.read_text(encoding="utf-8", errors="surrogateescape")
    if case == "c-davis-2d-inlet":
        assert FROM_PIPE in text
        text = text.replace(FROM_PIPE, FROM_AREA2)
    elif case == "c-davis-two-pumps":
        # Station blocks must be contiguous: a blank line ends the pump-station section.
        anchor = "      16      25\n"
        assert text.count(anchor) == 1
        text = text.replace(anchor, anchor + SECOND_DAVIS, 1)
    elif case == "c-beaver-pump":
        inlet, outlet = beaver_centerline(project)
        line = fixed(inlet[0]) + fixed(inlet[1]) + fixed(outlet[0]) + fixed(outlet[1])
        block = BEAVER_PUMP.format(centerline=line)
        anchor = "LCMann Time="
        text = text.replace(anchor, block + anchor, 1)
    path.write_text(text, encoding="utf-8", errors="surrogateescape")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path, help="Folder holding davis702 and beaver702")
    parser.add_argument("scratch", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("--case", action="append", choices=sorted(CASES))
    args = parser.parse_args()
    if args.scratch.resolve().drive.upper() != "D:":
        parser.error("native fixture runs require a local D: scratch folder")
    for case in args.case or CASES:
        folder, stem, plan, geometry = CASES[case]
        target = args.fixtures / case
        target.mkdir(parents=True, exist_ok=False)
        runs, statuses = [], []
        for trial in (1, 2):
            run = args.scratch / f"{case}-{trial}"
            shutil.copytree(args.sources / folder, run)
            keep_plan(run / f"{stem}.prj", plan)
            edit_text(run, case, stem, geometry)
            if trial == 1:
                shutil.copyfile(run / f"{stem}.{geometry}", target / f"input.{geometry}")
            ras = init_ras_project(run, "7.0.2", ras_object="new")
            result = GeomPreprocessor.run_geometry_preprocessor(
                plan, ras_object=ras, max_wait=1800, geometry_only=True)
            details = {key: (value if isinstance(value, (str, int, float, bool, type(None))) else repr(value))
                       for key, value in vars(result).items()} if hasattr(result, "__dict__") else repr(result)
            (target / f"native-{trial}.json").write_text(json.dumps(details, indent=2, default=str) + "\n")
            hdf = run / f"{stem}.{geometry}.hdf"
            statuses.append(bool(result))
            runs.append({prefix: inventory(hdf, prefix) for prefix in PREFIXES})
            if trial == 1:
                shutil.copyfile(hdf, target / "native.hdf")
        receipt = {"source": str(args.sources / folder), "plan": plan, "native_success": statuses,
                   "repeat": {prefix: matching(runs[0][prefix], runs[1][prefix]) for prefix in PREFIXES}}
        receipt["all_repeat"] = all(all(v.values()) for v in receipt["repeat"].values())
        (target / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for file in target.iterdir():
            file.chmod(stat.S_IREAD)
        print(case, statuses, receipt["all_repeat"], flush=True)


if __name__ == "__main__":
    main()
