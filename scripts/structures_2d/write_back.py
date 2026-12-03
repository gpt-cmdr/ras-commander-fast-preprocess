"""Write a ``ras-preprocess structures --out`` bundle into a new HEC-RAS 7.0.2 geometry HDF.

The source geometry named in the bundle manifest is copied to ``output`` (which must not
exist); the original is never modified. Each bundle dataset replaces the dataset of the same
name in ``Geometry/Structures`` with the native 7.0.2 storage layout: one-dimensional compound
records, maximum shape unlimited, one chunk of the full length, gzip level 1, no attributes.
A table with zero rows is deleted rather than written, as RAS Mapper does.

Datasets the manifest marks ``"qualified": false`` (bitwise on some but not every native
fixture) are refused unless ``--include-unqualified`` is given. The written bytes are read back
and compared before the output file is created. The root ``File Version`` must be
``HEC-RAS 7.0.2 October 2026``.

Usage::

    python write_back.py <bundle dir> <output g.hdf> [--include-unqualified]
"""
import argparse
import json
from pathlib import Path
import shutil
import tempfile

import h5py
import numpy as np

FILE_VERSION = b"HEC-RAS 7.0.2 October 2026"
GROUP = "Geometry/Structures"
ALLOWED = {
    "2DBR Faces", "2DBR Cells", "2DBR US Cells", "2DBR DS Cells", "2DBR BU Faces",
    "2DBR BD Faces", "Default Weir Connectivity",
}


def read_bundle(bundle, include_unqualified):
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("group") != GROUP:
        raise ValueError(f"bundle group must be {GROUP!r}")
    arrays = {}
    for entry in manifest["datasets"]:
        name, filename = entry["name"], entry["file"]
        if name not in ALLOWED or name in arrays or Path(filename).name != filename:
            raise ValueError(f"invalid bundle entry {name!r}")
        if not entry.get("qualified", False) and not include_unqualified:
            raise ValueError(f"{name} is not qualified; pass --include-unqualified for validation")
        dtype = np.dtype([tuple(field) for field in entry["dtype"]])
        data = np.fromfile(bundle / filename, dtype=dtype)
        if data.shape != tuple(entry["shape"]):
            raise ValueError(f"{name}: {data.shape} rows, manifest says {entry['shape']}")
        arrays[name] = data
    if not arrays:
        raise ValueError("the bundle has no datasets")
    return Path(manifest["geometry"]), arrays


def write(group, arrays):
    for name, data in arrays.items():
        if name in group:
            del group[name]
        if len(data) == 0:
            continue
        group.create_dataset(name, data=data, maxshape=(None,), chunks=(len(data),),
                             compression="gzip", compression_opts=1)


def check(group, arrays):
    for name, data in arrays.items():
        if len(data) == 0:
            if name in group:
                raise ValueError(f"{name} should have been deleted")
            continue
        stored = group[name]
        if stored.dtype != data.dtype or stored.shape != data.shape or stored[()].tobytes() != data.tobytes():
            raise ValueError(f"exact readback failed for {stored.name}")


def write_back(bundle, output, include_unqualified=False):
    source, arrays = read_bundle(bundle, include_unqualified)
    if output.exists():
        raise FileExistsError(output)
    with h5py.File(source, "r") as f:
        if f.attrs.get("File Version") != FILE_VERSION:
            raise ValueError(f"{source}: File Version must be {FILE_VERSION.decode()}")
        if GROUP not in f:
            raise ValueError(f"{source} has no {GROUP}")
    with tempfile.TemporaryDirectory(prefix=".structures-writeback-", dir=output.parent) as tmp:
        staged = Path(tmp) / "geometry.hdf"
        shutil.copyfile(source, staged)
        with h5py.File(staged, "r+") as f:
            write(f[GROUP], arrays)
        with h5py.File(staged, "r") as f:
            check(f[GROUP], arrays)
        with output.open("xb") as dst:
            try:
                with staged.open("rb") as src:
                    shutil.copyfileobj(src, dst)
            except BaseException:
                dst.close()
                output.unlink()
                raise
    return sorted(arrays)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--include-unqualified", action="store_true")
    args = parser.parse_args()
    written = write_back(args.bundle, args.output, args.include_unqualified)
    print(json.dumps({"output": str(args.output), "datasets": written}))


if __name__ == "__main__":
    main()
