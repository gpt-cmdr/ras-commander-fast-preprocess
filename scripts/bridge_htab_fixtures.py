"""Replay clean HEC-RAS 7.0.2 bridge fixtures through RAS Commander on I:."""

import argparse
import hashlib
import json
import os
import shutil
import tempfile
import time
from pathlib import Path

import h5py
import numpy as np
from ras_commander import RasPlan, RasPrj, init_ras_project
from ras_commander.geom import GeomBridge, GeomPreprocessor

from bridge_native_runtime import MIN_NATIVE_WAIT_SECONDS, native_wait, require_clb06_lease

TABLES = "Geometry/Structures/Property Tables"
VERSION = "HEC-RAS 7.0.2 October 2026"


def fingerprint(value, dtype=None):
    array = np.asarray(value, dtype=dtype)
    if array.dtype.hasobject:
        raise TypeError(f"cannot fingerprint variable-length storage: {array.dtype}")
    return {
        "dtype": array.dtype.str,
        "shape": list(array.shape),
        "sha256": hashlib.sha256(array.tobytes()).hexdigest(),
    }


def attrs(group):
    return {
        "@" + name: fingerprint(value, group.attrs.get_id(name).dtype)
        for name, value in group.attrs.items()
    }


def inventory(path):
    with h5py.File(path) as hdf:
        version = hdf.attrs["File Version"]
        if isinstance(version, bytes):
            version = version.decode("ascii")
        if version != VERSION:
            raise ValueError(f"{path}: expected {VERSION}, found {version}")
        tables = hdf[TABLES]
        result = {"group_attributes": attrs(tables), "structures": {}}
        types = {
            row["Groupname"].decode().strip(): row["Type"].decode().strip()
            for row in hdf["Geometry/Structures/Attributes"]
        }
        for name, group in tables.items():
            if types.get(name) == "Bridge":
                result["structures"][name] = {
                    **attrs(group),
                    **{n: fingerprint(d[...], d.dtype) for n, d in group.items()},
                }
    if not result["structures"]:
        raise ValueError(f"{path}: no single-bridge property tables")
    return result


def first_difference(first, second):
    a, b = np.asarray(first), np.asarray(second)
    if a.dtype != b.dtype or a.shape != b.shape:
        return {"first_shape": list(a.shape), "second_shape": list(b.shape),
                "first_dtype": a.dtype.str, "second_dtype": b.dtype.str}
    raw_a = a.ravel().view(np.uint8).reshape(a.size, a.dtype.itemsize)
    raw_b = b.ravel().view(np.uint8).reshape(b.size, b.dtype.itemsize)
    indices = np.flatnonzero(np.any(raw_a != raw_b, axis=1))
    if not len(indices):
        return None
    i = indices[0]
    left, right = a.flat[i].item(), b.flat[i].item()
    mismatch = {"index": [int(j) for j in np.unravel_index(i, a.shape)],
                "first": repr(left), "second": repr(right), "unequal": len(indices)}
    if a.dtype.kind in "fiu":
        mismatch["first_absolute"] = abs(float(left) - float(right))
        errors = np.abs(a.flatten()[indices].astype("f8") - b.flatten()[indices].astype("f8"))
        finite = errors[np.isfinite(errors)]
        mismatch["max_absolute"] = float(finite.max()) if finite.size else None
    return mismatch


def compare(first, second, a, b):
    with h5py.File(first) as fa, h5py.File(second) as fb:
        left, right = fa[TABLES], fb[TABLES]
        diffs = {}
        for name in a["structures"].keys() | b["structures"].keys():
            x, y = a["structures"].get(name), b["structures"].get(name)
            if x is None or y is None:
                diffs[name] = {"missing": "first" if x is None else "second"}
                continue
            if x == y:
                continue
            for field in x.keys() | y.keys():
                if x.get(field) == y.get(field):
                    continue
                if field not in x or field not in y:
                    detail = {"missing": "first" if field not in x else "second"}
                elif field.startswith("@"):
                    attr = field[1:]
                    detail = first_difference(left[name].attrs[attr], right[name].attrs[attr])
                else:
                    detail = first_difference(left[name][field][...], right[name][field][...])
                diffs.setdefault(name, {})[field] = detail or {
                    "first": x[field], "second": y[field],
                }
        if a["group_attributes"] != b["group_attributes"]:
            diffs["group_attributes"] = [a["group_attributes"], b["group_attributes"]]
        return diffs


def stage(source, target):
    # These replay sources are already extracted. Geometry/plan outputs and
    # generated preprocessing files are deliberately excluded from the copy.
    for path in source.iterdir():
        suffix = path.suffix.lower()
        if path.is_file() and (
            suffix in {".prj", ".rasmap", ".dss", ".gis"}
            or (len(suffix) == 4 and suffix[1] in "pguf" and suffix[2:].isdigit())
            or (suffix == ".hdf" and path.with_suffix("").suffix[1:2].lower() == "u")
        ):
            shutil.copyfile(path, target / path.name)


def native(args, target):
    stage(args.source, target)
    project = RasPrj()
    init_ras_project(target, "7.0.2", ras_object=project, hide_intro=True)
    plan_path = Path(RasPlan.get_plan_path(args.plan, ras_object=project))
    plan = project.plan_df.loc[project.plan_df["full_path"].map(Path) == plan_path].iloc[0]
    geom_path = Path(RasPlan.get_geom_path(plan["geometry_number"], ras_object=project))
    if args.method:
        bridge = ("Beaver Creek", "Kentwood", "5.4")
        method = args.method if args.method != "pressure-weir" else "energy"
        GeomBridge.set_hydraulic_methods(
            geom_path, *bridge, low_flow_method=method,
            high_flow_method="pressure_weir" if args.method == "pressure-weir" else "energy",
            use_energy=method == "energy", use_momentum=method == "momentum",
            use_yarnell=method == "yarnell", use_wspro=method == "wspro",
            momentum_cd=1.2 if method == "momentum" else None,
            yarnell_k=1.05 if method == "yarnell" else None,
            create_backup=False,
            # Kentwood inputs that preprocess cleanly (RAS Commander PR #910
            # setter; HEC-RAS checks these whenever WSPRO is enabled).
            **({"wspro": {
                "left_top_elevation": 216.93, "right_top_elevation": 216.93,
                "left_toe_elevation": 213.4, "right_toe_elevation": 213.5,
                "abutment_type": 1, "bridge_opening_width": 40.0,
            }} if method == "wspro" else {}),
        )
    if args.slope is not None:
        key = b"Unsteady Bridges Friction Slope Method="
        records = plan_path.read_bytes().splitlines(keepends=True)
        matching = [i for i, line in enumerate(records) if line.startswith(key)]
        if len(matching) != 1:
            raise ValueError("expected one authored bridge friction-slope method")
        i = matching[0]
        ending = b"\r\n" if records[i].endswith(b"\r\n") else b"\n"
        records[i] = key + f" {args.slope} ".encode("ascii") + ending
        plan_path.write_bytes(b"".join(records))

    hdf = geom_path.with_suffix(geom_path.suffix + ".hdf")
    hdf.unlink(missing_ok=True)
    RasPlan.set_geom_preprocessor(plan_path, run_htab=-1, use_ib_tables=0, ras_object=project)
    if hasattr(RasPlan, "set_use_existing_ib_tables"):
        RasPlan.set_use_existing_ib_tables(plan_path, False, ras_object=project)
    authored = [
        line.replace(" ", "")
        for line in plan_path.read_text(errors="replace").splitlines()
        if line.startswith(("Run HTab=", "UNET Use Existing IB Tables="))
    ]
    if sorted(authored) != ["RunHTab=-1", "UNETUseExistingIBTables=0"]:
        raise ValueError(f"{plan_path}: unexpected preprocessing switches {authored}")
    require_clb06_lease(args.native_queue_ticket)
    start = time.perf_counter()
    run = GeomPreprocessor.run_geometry_preprocessor(
        args.plan, ras_object=project, max_wait=args.max_wait, force=False,
        geometry_only=True, native_worker_threads=1,
    )
    seconds = time.perf_counter() - start
    if not run.success or not hdf.is_file():
        raise RuntimeError(f"{target}: {run}")
    return hdf, seconds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("plan")
    parser.add_argument("output", type=Path, help="new case directory on I:")
    parser.add_argument("--slope", type=int, choices=range(1, 5))
    parser.add_argument("--method", choices=["energy", "momentum", "yarnell", "wspro", "pressure-weir"])
    parser.add_argument("--max-wait", type=native_wait, default=MIN_NATIVE_WAIT_SECONDS)
    parser.add_argument("--native-queue-ticket", help="lease ticket from the CLB06 launcher with a live heartbeat")
    args = parser.parse_args()
    args.output = args.output.resolve()
    if os.name != "nt" or args.output.drive.upper() != "I:":
        parser.error("native replays require a local output directory on I:")
    require_clb06_lease(args.native_queue_ticket)
    args.output.mkdir(parents=True)
    with tempfile.TemporaryDirectory(prefix="run-", dir=args.output) as folder:
        case = Path(folder)
        a, b = case / "a", case / "b"
        a.mkdir()
        b.mkdir()
        first, elapsed_a = native(args, a)
        print(f"first native run finished in {elapsed_a:.3f} s", flush=True)
        second, elapsed_b = native(args, b)
        print(f"second native run finished in {elapsed_b:.3f} s", flush=True)
        first_index, second_index = inventory(first), inventory(second)
        diffs = compare(first, second, first_index, second_index)
        receipt = {
            "source": str(args.source),
            "plan": args.plan,
            "method_override": args.method,
            "friction_override": args.slope,
            "native_wall_seconds": [elapsed_a, elapsed_b],
            "first_run": first_index,
            "second_run": second_index,
            "differences": diffs,
        }
        (args.output / "native.json").write_text(json.dumps(receipt, indent=2) + "\n")
        shutil.move(first, args.output / first.name)
        if diffs:
            shutil.move(second, args.output / f"second-{second.name}")
            raise SystemExit("native bridge datasets differ across the two runs")


if __name__ == "__main__":
    main()
