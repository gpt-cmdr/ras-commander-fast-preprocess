"""Author culvert fixtures that never reach the roadway.

Each variant copies a staged culvert source and authors HTAB HW Max below
the roadway weir minimum plus 0.01 together with an HTAB Max Flow whose
headwater lies below HW Max. Native then accepts
the authored maximum at once, skips the lower range search, and every
free-flow and submerged point solve stays inside the barrel, so a whole
structure table can be compared without the culvert/roadway iteration.
No HEC-RAS process is started here.
"""

import argparse
from pathlib import Path

from ras_commander.geom import GeomBridge

from bridge_htab_fixtures import stage

LOCATION = ("Beaver Creek", "Kentwood", "5.4")


def variant(source, target, hw_max, max_flow):
    target.mkdir(parents=True)
    stage(source, target)
    geom = next(target.glob("*.g01"))
    # use_user_curves=0 keeps the native curve counts.
    GeomBridge.set_htab(geom, *LOCATION, hw_max=hw_max, max_flow=max_flow, use_user_curves=0)
    htab = GeomBridge.get_htab(geom, *LOCATION)
    print(f"{target.name}: {htab}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("cases", nargs="+",
                        help="name=source_folder=hw_max=max_flow")
    args = parser.parse_args()
    if args.output.resolve().drive.upper() != "D:":
        parser.error("fixture inputs must be staged on D:")
    for case in args.cases:
        name, folder, hw_max, max_flow = case.split("=")
        variant(Path(folder), args.output / name, float(hw_max), float(max_flow))


if __name__ == "__main__":
    main()
