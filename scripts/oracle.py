import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

CORE = (
    "Cells Center Manning's n", "Cells Minimum Elevation", "Cells Surface Area",
    "Cells Volume Elevation Info", "Cells Volume Elevation Values",
    "Faces Area Elevation Info", "Faces Area Elevation Values",
    "Faces Low Elevation Centroid", "Faces Minimum Elevation",
)
EXTENSIONS = ("FacePoints Elevation", "Faces Profile Info", "Faces Profile Values")
TOPOLOGY = (
    "Cells Center Coordinate", "Cells Face and Orientation Info",
    "Cells Face and Orientation Values", "Cells FacePoint Indexes",
    "FacePoints Cell Index Values", "FacePoints Cell Info", "FacePoints Coordinate",
    "FacePoints Face and Orientation Info", "FacePoints Face and Orientation Values",
    "FacePoints Is Perimeter", "Faces Cell Indexes", "Faces FacePoint Indexes",
    "Faces NormalUnitVector and Length", "Faces Perimeter Info", "Faces Perimeter Values",
    "Perimeter",
)
CLASSIFICATIONS = ("Infiltration", "Percent Impervious", "Sediment Bed Material", "Porosity")


def sha_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def json_value(value):
    if isinstance(value, bytes):
        return value.decode("ascii", errors="backslashreplace")
    if isinstance(value, np.ndarray):
        return json_value(value.tolist())
    if isinstance(value, list):
        return [json_value(item) for item in value]
    if isinstance(value, np.generic):
        return json_value(value.item())
    return value


def dataset_record(dataset):
    if dataset.dtype.hasobject or dataset.shape is None:
        raise ValueError(f"Unsupported dataset encoding: {dataset.name}")
    digest = hashlib.sha256()
    if dataset.ndim:
        row_size = max(1, dataset.dtype.itemsize * int(np.prod(dataset.shape[1:])))
        block = max(1, (8 * 1024 * 1024) // row_size)
        for start in range(0, dataset.shape[0], block):
            digest.update(dataset[start:start + block].tobytes())
    else:
        digest.update(np.asarray(dataset[()]).tobytes())
    return {
        "shape": list(dataset.shape),
        "hdf5_type_hex": dataset.id.get_type().encode().hex(),
        "dtype": str(dataset.dtype),
        "sha256": digest.hexdigest(),
        "attributes": {name: json_value(dataset.attrs[name]) for name in dataset.attrs},
    }


def count_active(info, values, columns):
    if info.ndim != 2 or info.shape[1] != 2:
        raise ValueError(f"Malformed index table: {info.name}")
    if values.ndim != 2 or values.shape[1] != columns:
        raise ValueError(f"Malformed value table: {values.name}")
    next_row = 0
    active = 0
    for start, count in info[:]:
        start, count = int(start), int(count)
        if count < 0 or (count and start != next_row):
            raise ValueError(f"Invalid packed range in {info.name}: {(start, count)}")
        if count:
            active += 1
            next_row += count
    if next_row != values.shape[0]:
        raise ValueError(f"Unindexed values in {values.name}")
    return active


def capture(path, dependencies=()):
    with h5py.File(path, "r") as hdf:
        geometry = hdf["Geometry"]
        areas = {}
        for name, group in geometry["2D Flow Areas"].items():
            if not isinstance(group, h5py.Group):
                continue
            missing = set(CORE + TOPOLOGY) - group.keys()
            if missing:
                raise ValueError(f"{name} missing {sorted(missing)}")
            cells = group["Cells Center Coordinate"].shape[0]
            faces = group["Faces Cell Indexes"].shape[0]
            if cells != group["Cells Volume Elevation Info"].shape[0]:
                raise ValueError(f"{name} volume index must have one row per cell")
            if faces != group["Faces Area Elevation Info"].shape[0]:
                raise ValueError(f"{name} area index must have one row per face")
            active = count_active(group["Cells Volume Elevation Info"],
                                  group["Cells Volume Elevation Values"], 2)
            count_active(group["Faces Area Elevation Info"],
                         group["Faces Area Elevation Values"], 4)
            records = {key: dataset_record(group[key]) for key in CORE + TOPOLOGY + EXTENSIONS
                       if key in group}
            for family in CLASSIFICATIONS:
                if family in group:
                    def capture_classification(key, obj):
                        if isinstance(obj, h5py.Dataset):
                            records[f"{family}/{key}"] = dataset_record(obj)
                    group[family].visititems(capture_classification)
            areas[name] = {
                "total_cells": cells, "cells_with_volume_curves": active, "faces": faces,
                "datasets": records,
            }
        if not areas:
            raise ValueError("No 2D flow areas")
        record = {
            "schema": 1, "file": path.name, "file_type": json_value(hdf.attrs["File Type"]),
            "file_version": json_value(hdf.attrs["File Version"]),
            "units": json_value(hdf.attrs.get("Units System", b"")),
            "projection": json_value(hdf.attrs.get("Projection", b"")),
            "areas": areas,
        }
    record["file_sha256"] = sha_file(path)
    text = path.with_suffix("")
    if text.is_file():
        record["geometry_text_sha256"] = sha_file(text)
    record["dependencies"] = {relative.as_posix(): sha_file(path.parent / relative)
                              for relative in dependencies}
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry_hdf", type=Path)
    parser.add_argument("--dependency", action="append", type=Path, default=[])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--capture", type=Path, help="Write a new oracle manifest")
    mode.add_argument("--verify", type=Path, help="Check an intact retained oracle")
    args = parser.parse_args()
    if args.capture:
        record = capture(args.geometry_hdf, args.dependency)
        with args.capture.open("x", encoding="utf-8") as stream:
            json.dump(record, stream, indent=2, sort_keys=True)
            stream.write("\n")
    else:
        expected = json.loads(args.verify.read_text(encoding="utf-8"))
        record = capture(args.geometry_hdf, map(Path, expected["dependencies"]))
        if record != expected:
            parser.exit(1, "Oracle identity, schema, or dataset content differs.\n")
        print(f"Verified {args.verify.name}")


if __name__ == "__main__":
    main()
