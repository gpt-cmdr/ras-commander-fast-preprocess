"""Author local culvert fixture inputs without launching HEC-RAS."""

import argparse
from pathlib import Path

from ras_commander.geom import GeomCulvert

from bridge_htab_fixtures import stage

# Shape, rise, span, FHWA chart and scale.
SHAPES = {
    "circular": (1, 6.0, 6.0, 1, 2),
    "box": (2, 4.0, 8.0, 11, 1),
    "pipe-arch": (3, 5.5, 8.0, 34, 1),
    "ellipse": (4, 4.0, 8.0, 29, 1),
    "arch": (5, 4.0, 8.0, 41, 1),
    "semicircle": (6, 6.0, 6.0, 41, 1),
    "low-arch": (7, 6.0, 20.0833, 52, 3),
    "high-arch": (8, 9.0, 20.6667, 52, 3),
    "conspan": (9, 4.0, 8.0, 60, 1),
}


def variants(source, output, names):
    location = ("Beaver Creek", "Kentwood", "5.4")
    for name in names:
        target = output / name
        target.mkdir(parents=True)
        stage(source, target)
        geom = target / "Beav_Culvert.g01"
        record = GeomCulvert.get_culverts(geom, *location).iloc[0].to_dict()
        stations = record["BarrelStations"]
        shape, rise, span, chart, scale = SHAPES[name]
        record.update(
            RecordType="Culvert", NumBarrels=1, Shape=shape, Rise=rise, Span=span,
            InletType=chart, OutletType=scale, EntranceLoss=0.0,
            UpstreamInvert=209.1, DownstreamInvert=207.1,
            BarrelStations=[stations[len(stations) // 2]],
        )
        GeomCulvert.set_culverts(geom, *location, [record])
        check = GeomCulvert.get_culverts(geom, *location)
        if len(check) != 1 or int(check.iloc[0]["NumBarrels"]) != 1:
            raise ValueError(f"{name}: expected one authored barrel")
        print(f"{name}: {geom}", flush=True)


def multiple(source, unsteady_template, output):
    """Keep the Example 4 geometry and supply an unsteady plan for HTAB generation."""
    output.mkdir(parents=True)
    stage(source, output)
    project = output / "MULTCULV.prj"
    text = project.read_text(encoding="ascii")
    project.write_text(text.replace("Flow File=f01", "Unsteady File=u01"), encoding="ascii")

    original_plan = unsteady_template / "Beav_Culvert.p01"
    lines = original_plan.read_text(encoding="ascii").splitlines()
    plan = output / "MULTCULV.P01"
    plan.write_text("\n".join(
        "Plan Title=Multiple Culverts HTAB" if line.startswith("Plan Title=")
        else "Short Identifier=Multi Culv HTAB" if line.startswith("Short Identifier=")
        else "DSS File=MULTCULV.dss" if line.startswith("DSS File=")
        else line for line in lines
        if not line.startswith(("Stage Flow Hydrograph=", "DSS Path="))
    ) + "\n", encoding="ascii")

    # The three flow/stage pairs are the original plan's steady boundaries.
    # A constant upstream series supplies the preprocessing-only unsteady input.
    reach = f"{'Spring Creek':16},{'Culvrt Reach':16}"
    up = f"Boundary Location={reach},{'20.535':8},        ,                ,                "
    down = f"Boundary Location={reach},{'20.000':8},        ,                ,                "
    boundary_options = ["DSS File=", "DSS Path=", "Use DSS=False",
                        "Use Fixed Start Time=False", "Fixed Start Date/Time=,",
                        "Is Critical Boundary=False", "Critical Boundary Flow="]
    flow_lines = [
        "Flow Title=Multiple Culverts HTAB boundaries", "Use Restart= 0 ", "Restart Filename=",
        f"Initial Flow Loc={reach},20.535,250", up, "Interval=1HOUR",
        "Flow Hydrograph= 100 ", *([f"{250:8}" * 10] * 10), *boundary_options,
        down, "Rating Curve= 3 ",
        "".join(f"{v:8g}" for v in (29.8, 250, 31.2, 400, 31.9, 600)),
        *boundary_options,
    ]
    (output / "MULTCULV.u01").write_text("\n".join(flow_lines) + "\n", encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    cases = parser.add_mutually_exclusive_group(required=True)
    cases.add_argument("--shapes", nargs="+", choices=SHAPES)
    cases.add_argument("--unsteady-template", type=Path)
    args = parser.parse_args()
    if args.output.resolve().drive.upper() != "D:":
        parser.error("fixture inputs must be staged on D:")
    if args.shapes:
        variants(args.source, args.output, args.shapes)
    else:
        multiple(args.source, args.unsteady_template, args.output)


if __name__ == "__main__":
    main()

