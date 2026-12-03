"""Verify paired native 7.0.2 HTAB outputs and freeze the first run as a fixture."""

import argparse
import hashlib
import json
import os
import shutil
import stat
from pathlib import Path

import h5py

GROUPS = (
    "Geometry/Cross Sections/Property Tables",
    "Geometry/GeomPreprocess/XSEC Properties",
    "Geometry/Cross Sections/Flow Distribution",
)
VERSION = "HEC-RAS 7.0.2 October 2026"


def inventory(path):
    result = {}
    with h5py.File(path, "r") as f:
        version = f.attrs["File Version"]
        if isinstance(version, bytes):
            version = version.decode("ascii")
        if version != VERSION:
            raise ValueError(f"{path}: expected {VERSION}, got {version}")
        for group in GROUPS:
            if group not in f:
                continue

            def collect(name, obj):
                if isinstance(obj, h5py.Dataset):
                    a = obj[...]
                    result[f"{group}/{name}"] = {
                        "shape": a.shape,
                        "dtype": a.dtype.str,
                        "sha256": hashlib.sha256(a.tobytes()).hexdigest(),
                    }

            f[group].visititems(collect)
    for name in ("XSEC Info", "XSEC Value", "Cell Info", "Cell Value"):
        if f"{GROUPS[0]}/{name}" not in result:
            raise ValueError(f"{path}: missing {name}")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case")
    p.add_argument("first_run", type=Path)
    p.add_argument("second_run", type=Path)
    p.add_argument("geometry_hdf")
    p.add_argument("plan_hdf")
    p.add_argument("--fixture-root", type=Path, default=os.environ.get("RAS_PREPROCESS_XS_FIXTURES"))
    args = p.parse_args()
    filenames = (args.geometry_hdf, args.plan_hdf)
    if any(Path(name).name != name for name in (*filenames, args.case)):
        p.error("case and HDF filenames must be single path components")
    receipt = {}
    for name in filenames:
        first = inventory(args.first_run / name)
        second = inventory(args.second_run / name)
        mismatches = sorted(key for key in first.keys() | second.keys() if first.get(key) != second.get(key))
        receipt[name] = {"datasets": first, "mismatches": mismatches}
    print(json.dumps(receipt, indent=2))
    if any(item["mismatches"] for item in receipt.values()):
        raise SystemExit("native HTAB datasets differ across runs")
    if args.fixture_root is None:
        return

    target = args.fixture_root / args.case
    staging = target.with_name(target.name + ".staging")
    if target.exists():
        raise FileExistsError(target)
    staging.mkdir(parents=True)
    for name in filenames:
        dst = staging / name
        shutil.copy2(args.first_run / name, dst)
        if inventory(dst) != receipt[name]["datasets"]:
            raise ValueError(f"fixture copy verification failed: {dst}")
        dst.chmod(stat.S_IREAD)
    manifest = staging / "native.json"
    manifest.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    manifest.chmod(stat.S_IREAD)
    staging.rename(target)


if __name__ == "__main__":
    main()
