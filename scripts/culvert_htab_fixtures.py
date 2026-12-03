"""Perform two guarded HEC-RAS 7.0.2 geometry replays on D:."""

import argparse
import json
import time
from pathlib import Path

import h5py
from ras_commander import RasPlan, RasPrj, init_ras_project
from ras_commander.geom import GeomPreprocessor

from bridge_htab_fixtures import TABLES, VERSION, attrs, compare, fingerprint, stage


def inventory(path):
    with h5py.File(path) as hdf:
        version = hdf.attrs["File Version"]
        if isinstance(version, bytes):
            version = version.decode("ascii")
        if version != VERSION:
            raise ValueError(f"{path}: expected {VERSION}, found {version}")
        tables = hdf[TABLES]
        types = {
            row["Groupname"].decode().strip(): row["Type"].decode().strip()
            for row in hdf["Geometry/Structures/Attributes"]
        }
        structures = {
            name: {
                **attrs(group),
                **{key: fingerprint(dataset[...], dataset.dtype) for key, dataset in group.items()},
            }
            for name, group in tables.items() if types.get(name) == "Culvert"
        }
        if not structures:
            raise ValueError(f"{path}: no culvert property tables")
        return {"group_attributes": attrs(tables), "structures": structures}


def replay(source, target, plan_number, timeout):
    target.mkdir()
    stage(source, target)
    project = RasPrj()
    init_ras_project(target, "7.0.2", ras_object=project, hide_intro=True)
    plan = Path(RasPlan.get_plan_path(plan_number, ras_object=project))
    row = project.plan_df.loc[project.plan_df["full_path"].map(Path) == plan].iloc[0]
    geom = Path(RasPlan.get_geom_path(row["geometry_number"], ras_object=project))
    output = geom.with_suffix(geom.suffix + ".hdf")
    if output.exists():
        raise ValueError(f"staged directory contains a geometry HDF: {output}")
    RasPlan.set_geom_preprocessor(plan, run_htab=-1, use_ib_tables=0, ras_object=project)
    flags = [
        line.replace(" ", "") for line in plan.read_text(errors="replace").splitlines()
        if line.startswith(("Run HTab=", "UNET Use Existing IB Tables="))
    ]
    if sorted(flags) != ["RunHTab=-1", "UNETUseExistingIBTables=0"]:
        raise ValueError(f"{plan}: unexpected preprocessing switches {flags}")
    start = time.perf_counter()
    result = GeomPreprocessor.run_geometry_preprocessor(
        plan_number, ras_object=project, max_wait=timeout, force=False,
        geometry_only=True, native_worker_threads=1,
    )
    elapsed = time.perf_counter() - start
    if not result.success or not output.is_file():
        raise RuntimeError(f"{target}: {result}")
    print(f"{target.name}: {elapsed:.3f} s", flush=True)
    return output, elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plan", default="01")
    parser.add_argument("--max-wait", type=int, default=1800)
    args = parser.parse_args()
    args.output = args.output.resolve()
    if args.output.drive.upper() != "D:":
        parser.error("the native replay output must be on D:")
    args.output.mkdir(parents=True)
    first, elapsed_a = replay(args.source, args.output / "a", args.plan, args.max_wait)
    second, elapsed_b = replay(args.source, args.output / "b", args.plan, args.max_wait)
    left, right = inventory(first), inventory(second)
    differences = compare(first, second, left, right)
    receipt = {
        "source": str(args.source),
        "plan": args.plan,
        "native_wall_seconds": [elapsed_a, elapsed_b],
        "first_run": left,
        "second_run": right,
        "differences": differences,
    }
    (args.output / "native.json").write_text(json.dumps(receipt, indent=2) + "\n")
    if differences:
        raise SystemExit("culvert datasets differ between native runs")
    print(f"{len(left['structures'])} culvert structures repeat bitwise")


if __name__ == "__main__":
    main()
