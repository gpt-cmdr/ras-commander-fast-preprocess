"""Build controlled 7.0.2 pipe gap oracles on local disk through RAS Commander."""
import argparse
from functools import partial
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling helper under python -I
from build_project_fixture import CONDUITS, build_fixture, widen  # noqa: E402

NODES = "Geometry/Pipe Nodes"
PUMPS = "Geometry/Pump Stations"
POLYLINES = "Geometry/Pipe Conduits/Polyline"
DAVIS = "DavisStormSystem"
BEAVER = "BeaverLakeSWMMImpor"
CASES = ("davis-pump-stale", "davis-pump-2d", "beaver-pump-stale", "beaver-pump-wide",
         "offset-crossing", "sharp-turn", "node-modified-terrain", "node-modified-outfall",
         "node-terrain-stale", "node-depth-stale", "weir-orifice", "weir-orifice-multi", "beaver-weir-orifice")
# Davis node 46 (P12-DI012) has one conduit; its crown (42.23 + 1.25) lies 0.09 ft under the
# stored terrain, so a reference elevation of 43.00 makes it a horizontal (surface) connection.
OUTFALL, OUTFALL_Z = 46, 43.0
# Node 62 (P13-DMH041, no top inlet) has one conduit with crown 43.18 under terrain 46.15. A
# stored reference of 42.5 tells a stored-attribute reader from a terrain resampler.
STALE, STALE_Z = 62, 42.5


def invalidate_pump_cells(f, side):
    """Seed a well-formed stale outlet table so a preserved table cannot pass."""
    ds = f[f"{PUMPS}/Pump Groups/Pumps/{side} Cells"]
    row = ds[0]
    row["Cell Index"] = -1
    row["Station End"] = 1
    ds[0] = row


def add_beaver_pump(f, template, wide):
    with h5py.File(template, "r") as davis:
        davis.copy(PUMPS, f["Geometry"])
    station = f[f"{PUMPS}/Attributes"]
    row = station[0]
    row["Inlet Pipe Node"] = b""
    row["Inlet SA/2D"] = b"US Beaver"
    row["Outlet SA/2D"] = b""
    row["Outlet Pipe Node"] = b"Base [DMH-1]"
    station[0] = row
    outlet = f[f"{NODES}/Points"][0]
    centers = f["Geometry/2D Flow Areas/US Beaver/Cells Center Coordinate"][()]
    inlet = centers[np.argmin(np.linalg.norm(centers - outlet - [65, 60], axis=1))]
    f[f"{PUMPS}/Points"][0] = (inlet + outlet) / 2
    if wide:
        group = f[f"{PUMPS}/Pump Groups/Attributes"]
        group["Width"] = 80.0
    pumps = f[f"{PUMPS}/Pump Groups/Pumps"]
    pumps["Centerline Points"][...] = [inlet, outlet]
    pumps.move("Outlet Cells", "Inlet Cells")


def reshape_conduit(f, index, fractions, departures):
    start, count, *_ = f[f"{POLYLINES} Info"][index]
    points = f[f"{POLYLINES} Points"]
    us, ds = points[[start, start + count - 1]]
    direction = ds - us
    perpendicular = np.array([-direction[1], direction[0]])
    points[start + 1:start + count - 1] = (
        us + np.outer(fractions, direction) + np.outer(departures, perpendicular)
    )


def edit_case(geom, rasmap, *, case, template):
    with h5py.File(geom, "r+") as f:
        if case.startswith("beaver-pump-"):
            add_beaver_pump(f, template, wide=case.endswith("-wide"))
        if case == "davis-pump-2d":
            # Both ends in 2D areas: the inlet leaves the pipe node for the area holding it.
            station = f[f"{PUMPS}/Attributes"]
            row = station[0]
            row["Inlet Pipe Node"] = b""
            row["Inlet SA/2D"] = b"area2"
            station[0] = row
        if case.endswith("-pump-stale") or case in ("beaver-pump-wide", "davis-pump-2d"):
            invalidate_pump_cells(f, "Inlet" if case.startswith("beaver-") else "Outlet")
        if case == "offset-crossing":
            # A long, crossing offset avoids the nonmonotonic-M check at individual bends.
            reshape_conduit(f, 37, [0.12, 0.65, 0.18, 0.61, 0.76, 0.89],
                            [0.15, 0.42, 0.43, 0.13, 0.11, 0.06])
        if case == "sharp-turn":
            # A short reversal between two long legs makes the inner M run backwards.
            reshape_conduit(f, 23, [0.25, 0.51, 0.509, 0.75], [0, 0, 0.001, 0])
        if case in ("weir-orifice-multi", "beaver-weir-orifice"):
            # Gate only: default cells (several faces) and zero offsets.
            ds = widen(f, CONDUITS, "DS Gate Type", 16)
            index = 5 if case == "weir-orifice-multi" else 0
            row = ds[index]
            row["DS Gate Type"] = b"Weir / Orifice"
            ds[index] = row
        if case == "weir-orifice":
            ds = widen(f, CONDUITS, "DS Gate Type", 16)
            row = ds[0]
            row["DS Gate Type"] = b"Weir / Orifice"
            row["Shape"] = b"Box"
            row["Span"], row["Rise"], row["Max Cell Length"] = 4, 2.5, 1000
            for end in ("US", "DS"):
                row[f"{end} Offset"] = 1
                row[f"{end} Elevation"] += 1
            ds[0] = row
        if case == "node-terrain-stale":
            # Stored reference only; the terrain is unchanged.
            # Write the one field: a whole-row write truncates full-width null-terminated names.
            f[f"{NODES}/Attributes"][STALE, "Terrain Elevation"] = np.float32(STALE_Z)
        if case == "node-depth-stale":
            # Stored depth only: invert + 1.0 lies under the crown, the terrain above it.
            f[f"{NODES}/Attributes"][STALE, "Depth"] = np.float32(1.0)
        if case == "node-modified-terrain":
            x, y = f[f"{NODES}/Points"][0]
            z = float(f[f"{NODES}/Attributes"]["Terrain Elevation"][0]) + 4.125
        if case == "node-modified-outfall":
            x, y = f[f"{NODES}/Points"][OUTFALL]
            z = OUTFALL_Z
    if case in ("node-modified-terrain", "node-modified-outfall"):
        from ras_commander.terrain.RasTerrainModWriter import RasTerrainModWriter

        terrain = geom.parent / "Terrain" / "Terrain (1).hdf"
        ring = [(x - 6, y - 6), (x - 6, y + 6), (x + 6, y + 6), (x + 6, y - 6)]
        RasTerrainModWriter.add_modification_polygon(
            terrain, "Pipe node test", ring, elevation_method="constant",
            elevation=z, rasmap_path=rasmap,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("davis", type=Path, help="Converted Davis project folder")
    parser.add_argument("beaver", type=Path, help="Converted BeaverLake project folder")
    parser.add_argument("scratch", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("--case", action="append", choices=CASES)
    args = parser.parse_args()
    if args.scratch.resolve().drive.upper() != "D:":
        parser.error("native fixture runs require a local D: scratch folder")
    for case in args.case or CASES:
        source, project, geometry = ((args.beaver, BEAVER, "g01") if case.startswith("beaver-")
                                     else (args.davis, DAVIS, "g02"))
        build_fixture(source, f"{project}.{geometry}.hdf", f"{project}.rasmap",
                      args.scratch, args.fixtures, case,
                      partial(edit_case, case=case, template=args.davis / f"{DAVIS}.g02.hdf"))


if __name__ == "__main__":
    main()
