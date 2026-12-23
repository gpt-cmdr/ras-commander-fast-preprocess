"""Write a ras-preprocess pipes validation bundle into a new geometry HDF."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import shutil
import sys
import tempfile

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hdf_writeback import CORRECTIONS_ATTRIBUTE, _packed


NETWORKS = "Geometry/Pipe Networks"
CONDUITS = "Geometry/Pipe Conduits"
PUMPS = "Geometry/Pump Stations/Pump Groups/Pumps"
PUMP_SIDES = {"Inlet Cells": {}, "Outlet Cells": {}}
PUMP_CELL_DTYPE = np.dtype([
    ("Pump Station ID", "<i4"),
    ("Pump Group ID", "<i4"),
    ("Pump ID", "<i4"),
    ("Cell Index", "<i4"),
    ("Station Start", "<f4"),
    ("Station End", "<f4"),
])
PROFILES = {
    "Terrain Profiles Info": {"Row": "Feature", "Column": ["Starting Index", "Count"]},
    "Terrain Profiles Values": {"Row": "Values", "Column": ["X", "Y"]},
}
DSS_MONTHS = "JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC".split()


def metadata(length):
    area = f"{length}^2"
    volume = f"{length}^3"
    tables = {
        "Conduit Indices": {"Row": "Conduit ID", "Column": ["Conduit ID"]},
        "Node Indices": {"Row": "Node ID", "Column": ["Node ID"]},
        "Cells Node and Conduit IDs": {"Row": "Cell", "Column": ["Node ID", "Conduit ID"]},
        "Cells Minimum Elevations": {"Row": "Cell", "Column": ["Minimum Elevation"]},
        "Faces Conduit ID and Stations": {},
    }
    for stem in ("Cells Face Indices", "Cells US Face Indices", "Cells DS Face Indices"):
        tables[f"{stem} Info"] = {"Row": "Cell", "Column": ["Starting Index", "Count"]}
        tables[f"{stem} Values"] = {"Row": "row", "Column": ["Face Index"]}
    for attrs in tables.values():
        attrs["Can Plot"] = "False"
    for stem, feature in (("Cell Polygons", "Polygon"), ("Face Polylines", "Polyline")):
        columns = ["Point Starting Index", "Point Count"]
        tables[f"{stem} Info"] = {"Row": "Feature", "Column": columns + [
            "Part Starting Index", "Part Count"], "Feature Type": feature}
        tables[f"{stem} Parts"] = {"Row": "Part", "Column": columns}
        tables[f"{stem} Points"] = {"Row": "Points", "Column": ["X", "Y", "M"]}
    for stem, row in (("Cell Property Table", "Cell"), ("Face Property Table", "Property Table"),
                      ("Face Shape Points", "Point"), ("Node Connectivity", "Node")):
        tables[f"{stem} Info"] = {"Row": row, "Column": ["Starting Index", "Count"]}
    tables.update({
        "Cell Property Table": {"Units": [length, length, area, ""]},
        "Cell Property Table Values": {"Row": "row", "Column": ["Volume", "Depth"],
                                       "Units": [volume, length]},
        "Face Property Table": {"Units": ["", "", length, "", "", ""]},
        "Face Property Table Values": {
            "Row": "row", "Column": ["Depth", "Area", "WP", "Top Width", "Crit Velocity", "n"],
            "Units": [length, area, length, length, f"{length}/s", "s/m^(1/3)"],
        },
        "Face Shape Points": {"Units": [""]},
        "Face Shape Points Values": {"Row": "row", "Column": ["x", "y"]},
        "Node Connectivity Values": {"Row": "", "Column": ["local nodeID"]},
        "Node Surface Connectivity": {},
    })
    return tables


def member(name):
    if not isinstance(name, str) or not name or "/" in name or name in {".", ".."}:
        raise ValueError(f"Invalid HDF member name {name!r}")
    return name


def read_arrays(bundle, entries, schema, *, allow_subset=False):
    arrays = {}
    for entry in entries:
        dataset = entry["name"]
        filename = entry["file"]
        if dataset in arrays or dataset not in schema or Path(filename).name != filename:
            raise ValueError(f"Invalid pipe bundle entry for {dataset!r}")
        dtype = entry["dtype"]
        if isinstance(dtype, list):
            dtype = [tuple(field) for field in dtype]
        arrays[dataset] = np.fromfile(bundle / filename, dtype=np.dtype(dtype)).reshape(entry["shape"])
    if not allow_subset and arrays.keys() != schema.keys():
        raise ValueError("Incomplete pipe bundle dataset inventory")
    return arrays


def write_arrays(group, arrays, schema):
    for name, data in arrays.items():
        if name in group:
            del group[name]
        ds = group.create_dataset(name, data=data, compression="gzip", compression_opts=1)
        for key, value in schema[name].items():
            ds.attrs[key] = np.asarray(value, dtype="S") if isinstance(value, list) else np.bytes_(value)


def check_arrays(group, arrays):
    for name, data in arrays.items():
        stored = group[name]
        if stored.dtype != data.dtype or stored.shape != data.shape or stored[...].tobytes() != data.tobytes():
            raise ValueError(f"Exact pipe HDF readback failed for {stored.name}")


def write_back(bundle, output):
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    source = Path(manifest["geometry"])
    if output.exists():
        raise FileExistsError(output)
    pump_only = manifest.get("pump_cells_only") is True
    with h5py.File(source) as f:
        products = {}
        profiles = {}
        if pump_only:
            if f.attrs.get("File Version") not in (
                b"HEC-RAS 7.0.2 October 2026", "HEC-RAS 7.0.2 October 2026"
            ):
                raise ValueError("Pump cell write-back requires HEC-RAS 7.0.2")
            if not manifest.get("pump_cells"):
                raise ValueError("Pump cell bundle has no datasets")
        else:
            if int(f[NETWORKS].attrs.get("Pin Property Tables", 0)):
                raise ValueError("Pipe property tables are pinned")
            units = f.attrs["Units System"]
            schema = metadata("ft" if units in (b"US Customary", "US Customary") else "m")
            for network in manifest["networks"]:
                name = member(network["name"])
                extents = np.asarray(network["extents"], dtype="<f8")
                if name in products or extents.shape != (4,) or not np.all(np.isfinite(extents)):
                    raise ValueError(f"Invalid network or extents for {name!r}")
                products[name] = extents, read_arrays(bundle, network["datasets"], schema)
            authored = {row["Name"].decode() for row in f[f"{NETWORKS}/Attributes"]}
            if not products or not products.keys() <= authored:
                raise ValueError("Bundle names do not match authored pipe networks")
            profiles = read_arrays(bundle, manifest["conduit_terrain_profiles"], PROFILES)
            info, values = (profiles[name] for name in PROFILES)
            if info.shape != (len(f[f"{CONDUITS}/Attributes"]), 2) or values.ndim != 2 or values.shape[1] != 2:
                raise ValueError("Conduit terrain profiles do not match the authored conduits")
            _packed(info, len(values), "Conduit Terrain Profiles", allow_zero=True)
        pump_cells = None
        if "pump_cells" in manifest:
            f[f"{PUMPS}/Attributes"]
            pump_cells = read_arrays(bundle, manifest["pump_cells"], PUMP_SIDES, allow_subset=True)
            for name, rows in pump_cells.items():
                if rows.dtype != PUMP_CELL_DTYPE or rows.ndim != 1 or not len(rows):
                    raise ValueError(f"Invalid pump cell dataset {name!r}")
    now = datetime.now()
    stamp = np.bytes_(f"{now:%d}{DSS_MONTHS[now.month - 1]}{now:%Y %H:%M:%S}")
    corrections = [] if pump_only else [c["id"] for c in manifest["corrections"]]
    with tempfile.TemporaryDirectory(prefix=".pipe-writeback-", dir=output.parent) as tmp:
        staged = Path(tmp) / "geometry.hdf"
        shutil.copyfile(source, staged)
        with h5py.File(staged, "r+") as f:
            if not pump_only:
                root = f[NETWORKS]
                for name in list(root):
                    if isinstance(root[name], h5py.Group) and (name in products or name not in authored):
                        del root[name]
                for name, (extents, arrays) in products.items():
                    g = root.create_group(name)
                    g.attrs["Version"] = np.bytes_("1.0.19")
                    g.attrs["Extents"] = extents
                    g.attrs["Data Date"] = stamp
                    g.attrs["Property Tables Last Computed"] = stamp
                    write_arrays(g, arrays, schema)
                write_arrays(f[CONDUITS], profiles, PROFILES)
            if pump_cells is not None:
                group = f[PUMPS]
                for name in PUMP_SIDES.keys() - pump_cells.keys():
                    if name in group:
                        del group[name]
                write_arrays(group, pump_cells, PUMP_SIDES)
            if corrections:
                existing = f.attrs.get(CORRECTIONS_ATTRIBUTE, b"")
                if isinstance(existing, bytes):
                    existing = existing.decode()
                ids = dict.fromkeys([*filter(None, existing.split(";")), *corrections])
                f.attrs[CORRECTIONS_ATTRIBUTE] = np.bytes_(";".join(ids))
        with h5py.File(staged) as f:
            for name, (_, arrays) in products.items():
                check_arrays(f[f"{NETWORKS}/{name}"], arrays)
            if not pump_only:
                check_arrays(f[CONDUITS], profiles)
            if pump_cells is not None:
                group = f[PUMPS]
                check_arrays(group, pump_cells)
                if any(name in group for name in PUMP_SIDES.keys() - pump_cells.keys()):
                    raise ValueError("Unexpected pump cell dataset after write-back")
        with output.open("xb") as dst:
            try:
                with staged.open("rb") as src:
                    shutil.copyfileobj(src, dst)
                dst.flush()
            except BaseException:
                dst.close()
                output.unlink()
                raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write_back(args.bundle, args.output)


if __name__ == "__main__":
    main()
