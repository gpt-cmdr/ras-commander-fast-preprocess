"""Write a ras-preprocess 1D cross-section bundle into a new HEC-RAS 7.0.2 HDF.

The bundle comes from ``ras-preprocess xs-htab GEOMETRY.g##.hdf --out DIR``:
``manifest.json`` plus one raw little-endian file per dataset. The bundle exists
only when every section, reach cell, junction cell and slice section of the
geometry was computed, so a written file never mixes engine and native tables.

The writer targets a geometry HDF (``.g##.hdf``) or a plan HDF (``.p##.hdf``),
whose ``Geometry`` group holds the same datasets. It

1. checks the target: root ``File Version`` ``HEC-RAS 7.0.2 October 2026``,
   the section identifiers and order of the bundle, and the authored inputs
   (``Geometry/Cross Sections`` inputs, centerline and junction attributes,
   units) against the input fingerprints recorded when the bundle was computed.
   The live source geometry must also match unless its check was disabled;
2. writes the compiled connectivity of the bundle's ``connectivity`` section
   (workstream S2): it replaces ``IBC_CON``, ``NODE2ICS``, ``Node Info``,
   ``Reach Connections``, ``Skyline`` and ``Storage Areas`` under
   ``Geometry/GeomPreprocess`` whole, with native contiguous layouts,
   space-padded strings and int32 group attributes, and writes
   ``Geometry/Storage Areas/Polygon Area`` (one chunk, deflate level 1).
   A bundle without that section requires the target's native connectivity
   tables and keeps them;
3. validates the bundle: inventory, dtypes, shapes, packed offsets and counts,
   finite values, strictly increasing table elevations;
4. copies the target to a temporary sibling, deletes and re-creates every 1D
   dataset with the native 7.0.2 layout (dtype, shape, maximum shape, chunks,
   deflate level 1, attributes and their string types), and writes the values
   (one-row chunks are compressed here and written directly);
5. reads every written dataset back and compares its bytes, checks that every
   other dataset in the file is unchanged, then publishes the result with an
   exclusive create and writes a receipt.

Usage::

    python scripts/xs_tables/write_back.py TARGET.hdf BUNDLE_DIR OUTPUT.hdf [--receipt R.json]

The target is opened read-only; never point OUTPUT at an original project file.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
import zlib
from pathlib import Path

import h5py
import numpy as np

FILE_VERSION = "HEC-RAS 7.0.2 October 2026"
CORRECTIONS_ATTRIBUTE = "ras-commander Corrections"
PRODUCER_ATTRIBUTE = "ras-commander Producer"
XS = "Geometry/Cross Sections"
PROPERTY_TABLES = f"{XS}/Property Tables"
FLOW = f"{XS}/Flow Distribution"
XSEC_PROPERTIES = "Geometry/GeomPreprocess/XSEC Properties"
STRUCTURES = "Geometry/Structures"
STRUCTURE_ATTRIBUTES = f"{STRUCTURES}/Attributes"
STRUCTURE_TABLES = f"{STRUCTURES}/Property Tables"
CULVERT_ATTRIBUTES = f"{STRUCTURES}/Culvert Groups/Attributes"
SLICES = ("Area", "Conveyance", "Flow Normalized Velocity Factor",
          "Flow Normalized Shear Factor", "Top Width", "Wetted Perimeter")
PROPERTIES_F4 = ("ELV", "Priessman Elevation", "Priessman Width", "SLGCH", "SLGV",
                 "Top of Pilot Channel", "ZINC", "ZMN", "ZSTRT", "Z_OB_Store")
PROPERTIES_I4 = ("Manning Flow Table", "Manning Seasonal Table")
RETAINED_GROUPS = ("IBC_CON", "NODE2ICS", "Node Info", "Reach Connections", "Skyline")
GEOM_PREPROCESS = "Geometry/GeomPreprocess"
POLYGON_AREA = "Geometry/Storage Areas/Polygon Area"
# Keep this inventory in sync with AUTHORED in the Rust bundle_inputs module.
AUTHORED = (
    f"{XS}/Attributes", f"{XS}/Station Elevation Info", f"{XS}/Station Elevation Values",
    f"{XS}/Manning's n Info", f"{XS}/Manning's n Values", f"{XS}/Ineffective Info",
    f"{XS}/Ineffective Blocks", f"{XS}/Obstruction Info", f"{XS}/Obstruction Blocks",
    f"{XS}/Deck Low Info", f"{XS}/Deck Low Values", f"{XS}/Deck High Info",
    f"{XS}/Deck High Values",
    "Geometry/River Centerlines/Attributes", "Geometry/Junctions/Attributes",
    # Inputs of the compiled connectivity and the storage-area polygon areas (workstream S2).
    STRUCTURE_ATTRIBUTES, "Geometry/Structures/Table Info", "Geometry/Structures/Profile Data",
    CULVERT_ATTRIBUTES,
    "Geometry/Storage Areas/Attributes",
    "Geometry/Storage Areas/Polygon Info", "Geometry/Storage Areas/Polygon Parts",
    "Geometry/Storage Areas/Polygon Points", "Geometry/2D Flow Areas/Attributes",
    "Geometry/Pump Stations/Attributes", "Geometry/Pumps/Attributes",
    "Geometry/SA Connections/Attributes", "Geometry/Pipe Networks/Attributes",
)
# Only bridge bundles depend on these authored datasets.
BRIDGE_AUTHORED = (
    f"{STRUCTURES}/Bridge Coefficient Attributes",
    f"{STRUCTURES}/Abutment Attributes",
    f"{STRUCTURES}/Abutment Data",
    f"{STRUCTURES}/Pier Attributes",
    f"{STRUCTURES}/Pier Data",
)
NODE_FIELDS = (("River", 16), ("Reach", 16), ("Station", 8), ("Name", 16), ("Type", 16))
HTAB_VARIABLES = (
    ("Elevation", "ft"), ("Area LOB", "ft^2"), ("Area Chan", "ft^2"), ("Area ROB", "ft^2"),
    ("Area Ineff LOB", "ft^2"), ("Area Ineff Chan", "ft^2"), ("Area Ineff ROB", "ft^2"),
    ("Conv LOB", "cfs"), ("Conv Chan", "cfs"), ("Conv ROB", "cfs"), ("WP LOB", "ft"),
    ("WP Chan", "ft"), ("WP ROB", "ft"), ("Mann N LOB", ""), ("Mann N Chan", ""),
    ("Mann N ROB", ""), ("Top Width", "ft"), ("Top Width LOB", "ft"), ("Top Width Chan", "ft"),
    ("Top Width ROB", "ft"), ("Alpha", ""), ("Storage Area", "ft^2"), ("Beta", ""),
)
CELL_VARIABLES = (("Elevation", "ft"), ("Volume", "ft^2"), ("Area", "ft^2"))
# 7.0.2's compression helper caps every chunk at floor(50,000 / columns) rows
# (at least one). The writers' own requests are larger except where noted.
CHUNK_ELEMENTS = 50_000


def chunk_rows(requested: int, columns: int) -> int:
    """Rows per chunk: the writer's request, capped by the 50,000-element helper."""
    return max(1, min(requested, CHUNK_ELEMENTS // columns))


def text_array(values, size: int) -> np.ndarray:
    return np.array([v.encode("ascii") for v in values], dtype=f"S{size}")


def layout(name: str, shape: tuple[int, ...], sections: int) -> dict:
    """The native 7.0.2 creation properties and attributes of one 1D dataset."""
    group, leaf = name.rsplit("/", 1)
    rows = shape[0]
    contiguous = {"chunks": None, "maxshape": shape, "compression": None}

    def chunked(rows_per_chunk: int, extendable: bool) -> dict:
        return {"chunks": (rows_per_chunk,) + shape[1:], "compression": 1,
                "maxshape": ((None,) + shape[1:]) if extendable else shape}

    if group == PROPERTY_TABLES:
        if leaf.endswith("Info"):
            cols = ["Starting Index", "Count"] + (["DS Cell"] if leaf == "XSEC Info" else [])
            return {**contiguous, "attrs": [("Column=", text_array(cols, 32))]}
        variables = HTAB_VARIABLES if leaf == "XSEC Value" else CELL_VARIABLES
        table = np.array([[a.encode(), b.encode()] for a, b in variables], dtype="S32")
        return {**chunked(1, True), "attrs": [("Variables", table)]}
    if group == FLOW:
        width = shape[1]
        if leaf in SLICES:
            attrs = {
                "Flow Normalized Shear Factor": [
                    ("Fraction Shear", np.bytes_(b"Multiply by Total Q^2 for Shear")),
                    ("Units", np.bytes_(b"lbf*s^2/ft^8"))],
                "Flow Normalized Velocity Factor": [
                    ("Fraction Velocity", np.bytes_(b"Multiply by Total Q for Velocity")),
                    ("Units", np.bytes_(b"1/ft^2"))],
            }.get(leaf, [])
            # The slice writer requests at most 120 rows per cross section.
            return {**chunked(chunk_rows(120 * sections, width), True), "attrs": attrs}
        if leaf == "Info":
            return {**chunked(chunk_rows(rows, 3), True), "attrs": []}
        if leaf == "Stations":
            return {**chunked(chunk_rows(rows, width), False), "attrs": [
                ("Flow Distribution Stations", np.bytes_(b"Flow Distribution station for XSEC"))]}
        if leaf == "Water Surface":
            return {**chunked(chunk_rows(100 * sections, 3), True), "attrs": [
                ("Column 1", np.bytes_(b"Water Surface Elevation")),
                ("Column 2", np.bytes_(b"Starting WSEL station for XSEC")),
                ("Column 3", np.bytes_(b"Ending WSEL station for XSEC"))]}
    if group == XSEC_PROPERTIES or (group.rsplit("/", 1)[0] == STRUCTURE_TABLES
                                   and leaf in ("Info", "Values")):
        return {**contiguous, "attrs": []}
    raise ValueError(f"no native layout for {name}")


def storage_rating_entries(manifest: dict) -> list[tuple[str, dict]]:
    raw = manifest.get("storage_ratings")
    if raw is None:
        single = manifest.get("storage_rating")
        raw = [] if single is None else [single]
    _check(isinstance(raw, list), "invalid storage ratings metadata")
    out: list[tuple[str, dict]] = []
    seen: set[str] = set()
    for idx, rating in enumerate(raw):
        _check(isinstance(rating, dict), "invalid storage rating metadata")
        name = rating.get("name")
        _check(isinstance(name, str) and name not in ("", ".", "..") and
               not any(c in name for c in '/\\:*?"<>|'),
               "invalid storage rating family name")
        _check(name not in seen, f"duplicate storage rating family {name!r}")
        seen.add(name)
        edited = rating.get("edited")
        _check(isinstance(edited, str) and len(edited) == 18 and edited.isascii(),
               "invalid storage rating edit timestamp")
        node = rating.get("structure_node")
        _check(type(node) is int and 0 < node <= np.iinfo(np.int32).max,
               "invalid storage rating structure node")
        curve_number = rating.get("curve_number", idx + 1)
        _check(type(curve_number) is int and curve_number == idx + 1,
               "invalid storage rating curve number")
        out.append((f"{STRUCTURE_TABLES}/{name}", rating))
    return out


def expected_inventory(manifest: dict) -> dict[str, tuple[str, int]]:
    """Dataset -> (dtype, column count or 0) the bundle must hold."""
    width = int(manifest["slice_width"])
    inv = {f"{PROPERTY_TABLES}/XSEC Info": ("<i4", 3), f"{PROPERTY_TABLES}/XSEC Value": ("<f4", 23),
           f"{PROPERTY_TABLES}/Cell Info": ("<i4", 2), f"{PROPERTY_TABLES}/Cell Value": ("<f4", 3),
           f"{FLOW}/Info": ("<i4", 3), f"{FLOW}/Stations": ("<f4", width + 1),
           f"{FLOW}/Water Surface": ("<f4", 3)}
    if manifest["junctions"]:
        inv[f"{PROPERTY_TABLES}/Junction Cell Info"] = ("<i4", 2)
        inv[f"{PROPERTY_TABLES}/Junction Cell Value"] = ("<f4", 3)
    inv.update({f"{FLOW}/{s}": ("<f4", width) for s in SLICES})
    inv.update({f"{XSEC_PROPERTIES}/{p}": ("<f4", 0) for p in PROPERTIES_F4})
    inv.update({f"{XSEC_PROPERTIES}/{p}": ("<i4", 0) for p in PROPERTIES_I4})
    for group, _ in storage_rating_entries(manifest):
        inv.update({f"{group}/Info": ("<i4", 2), f"{group}/Values": ("<f4", 2)})
    return inv


def load_bundle(bundle: Path) -> tuple[dict, dict[str, np.ndarray]]:
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("kind") != "ras-preprocess 1D cross-section tables":
        raise ValueError("not a 1D cross-section bundle")
    if manifest.get("qualification_replay", False) is not False:
        raise ValueError("storage-area qualification replay is comparison-only")
    if manifest.get("file_version") != FILE_VERSION:
        raise ValueError(f"bundle file version {manifest.get('file_version')!r} != {FILE_VERSION!r}")
    inventory = expected_inventory(manifest)
    arrays = {}
    for entry in manifest["datasets"]:
        name, filename = entry["dataset"], entry["file"]
        if name in arrays or name not in inventory or Path(filename).name != filename:
            raise ValueError(f"unexpected bundle entry {name!r}")
        dtype, cols = inventory[name]
        if entry["dtype"] != dtype:
            raise TypeError(f"{name}: dtype {entry['dtype']} != {dtype}")
        a = np.fromfile(bundle / filename, dtype=np.dtype(dtype))
        shape = tuple(int(x) for x in entry["shape"])
        if a.size != int(np.prod(shape)) or (cols and (len(shape) != 2 or shape[1] != cols)) or (
                not cols and shape != (manifest["section_count"],)):
            raise ValueError(f"{name}: shape {shape} does not fit the layout")
        arrays[name] = a.reshape(shape)
    missing = sorted(set(inventory) - set(arrays))
    if missing:
        raise ValueError(f"bundle lacks {missing}")
    return manifest, arrays


def node_dtype() -> np.dtype:
    return np.dtype([(n, f"S{w}") for n, w in NODE_FIELDS] + [("Snet Type", "<i4")])


def load_connectivity(bundle: Path, manifest: dict) -> tuple[dict, dict[str, np.ndarray]]:
    """The compiled connectivity products (workstream S2). Strings hold their space padding."""
    conn = manifest.get("connectivity")
    if conn is None:
        return {}, {}
    groups = conn["groups"]
    _check(all(g.startswith(GEOM_PREPROCESS + "/") and g.rsplit("/", 1)[1] in RETAINED_GROUPS + ("Storage Areas",)
               for g in groups), "unexpected connectivity group")
    arrays: dict[str, np.ndarray] = {}
    for entry in conn["datasets"]:
        name, filename, dtype = entry["dataset"], entry["file"], entry["dtype"]
        _check(Path(filename).name == filename and name not in arrays, f"unexpected bundle entry {name!r}")
        _check(name == POLYGON_AREA or name.rsplit("/", 1)[0] in groups or name.rsplit("/", 2)[0] in groups,
               f"{name}: outside the connectivity groups")
        if dtype == "node-attributes":
            dt = node_dtype()
            _check([list(f) for f in entry["fields"]] == [[n, f"|S{w}"] for n, w in NODE_FIELDS] + [["Snet Type", "<i4"]],
                   f"{name}: unexpected fields")
        else:
            _check(dtype in ("<i4", "<f4", "<f8") or (dtype.startswith("|S") and dtype[2:].isdigit()),
                   f"{name}: unexpected dtype {dtype}")
            dt = np.dtype(dtype)
        raw = (bundle / filename).read_bytes()
        shape = tuple(int(x) for x in entry["shape"])
        _check(len(raw) == dt.itemsize * int(np.prod(shape)), f"{name}: size does not fit {shape}")
        arrays[name] = np.frombuffer(raw, dtype=dt).reshape(shape)
    for name, a in arrays.items():
        if a.dtype.kind == "f":
            _check(bool(np.all(np.isfinite(a))), f"{name}: non-finite values")
    attrs = [(a["group"], a["name"], int(a["value"])) for a in conn["group_attributes"]]
    _check(all(g in groups for g, _, _ in attrs) and all(t == "<i4" for t in (a["dtype"] for a in conn["group_attributes"])),
           "unexpected connectivity attribute")
    return {"groups": groups, "attributes": attrs}, arrays


def spacepad_type(size: int):
    tid = h5py.h5t.C_S1.copy()
    tid.set_size(size)
    tid.set_strpad(h5py.h5t.STR_SPACEPAD)
    return tid


def native_type(a: np.ndarray):
    """The HDF5 file type of a connectivity dataset, as native 7.0.2 writes it."""
    if a.dtype.names:
        tid = h5py.h5t.create(h5py.h5t.COMPOUND, a.dtype.itemsize)
        for name in a.dtype.names:
            dt, offset = a.dtype.fields[name][:2]
            member = spacepad_type(dt.itemsize) if dt.kind == "S" else h5py.h5t.STD_I32LE
            tid.insert(name.encode(), offset, member)
        return tid
    if a.dtype.kind == "S":
        return spacepad_type(a.dtype.itemsize)
    return {"<i4": h5py.h5t.STD_I32LE, "<f4": h5py.h5t.IEEE_F32LE, "<f8": h5py.h5t.IEEE_F64LE}[a.dtype.str]


def raw_read(d: h5py.Dataset) -> bytes:
    """A dataset's stored bytes, read with its own file type (keeps string padding)."""
    tid = d.id.get_type()
    buf = np.empty(d.shape, dtype=d.dtype)
    if d.size:
        d.id.read(h5py.h5s.ALL, h5py.h5s.ALL, buf, mtype=tid)
    return buf.tobytes()


def write_connectivity(f: h5py.File, conn: dict, arrays: dict[str, np.ndarray]) -> None:
    """Replace each connectivity group whole: contiguous datasets and int32 scalar attributes."""
    for group in conn["groups"]:
        if group in f:
            del f[group]
        f.require_group(group)
    for name, a in sorted(arrays.items()):
        group, leaf = name.rsplit("/", 1)
        g = f.require_group(group)
        if leaf in g:
            del g[leaf]
        tid = native_type(a)
        space = h5py.h5s.create_simple(a.shape, a.shape)
        dcpl = h5py.h5p.create(h5py.h5p.DATASET_CREATE)
        if name == POLYGON_AREA:
            # Managed completion writes it chunked as one chunk, deflate level 1.
            dcpl.set_chunk(a.shape)
            dcpl.set_deflate(1)
        dsid = h5py.h5d.create(g.id, leaf.encode(), tid, space, dcpl=dcpl)
        if a.size:
            dsid.write(h5py.h5s.ALL, h5py.h5s.ALL, np.ascontiguousarray(a), mtype=tid)
    for group, name, value in conn["attributes"]:
        f[group].attrs.create(name, np.int32(value), dtype=np.dtype("<i4"))


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _packed(info: np.ndarray, rows: int, what: str) -> np.ndarray:
    starts, counts = info[:, 0].astype(np.int64), info[:, 1].astype(np.int64)
    _check(bool(np.all(counts >= 1)), f"{what}: empty table")
    _check(np.array_equal(starts, np.concatenate(([0], np.cumsum(counts[:-1])))), f"{what}: not contiguous")
    _check(int(counts.sum()) == rows, f"{what}: Info does not cover Value")
    return counts


def _terminal_cell_rows(info: np.ndarray, rows: int) -> set[int] | None:
    if info.ndim != 2 or info.shape[1] != 2 or info.dtype.kind not in ("i", "u"):
        return None
    starts = info[:, 0].astype(np.int64)
    counts = info[:, 1].astype(np.int64)
    if np.any(starts < 0) or np.any(counts < 0) or np.any(starts + counts > rows):
        return None
    return {int(s + c - 1) for s, c in zip(starts, counts) if c > 0}


def _check_finite_table(
    name: str,
    values: np.ndarray,
    target: h5py.File,
    written_cell_info: np.ndarray | None = None,
) -> None:
    if name.endswith(("Priessman Elevation", "Top of Pilot Channel")):
        return
    nonfinite = ~np.isfinite(values)
    if not np.any(nonfinite):
        return
    if name == f"{PROPERTY_TABLES}/Cell Value" and PRODUCER_ATTRIBUTE not in target.attrs:
        native = target.get(name)
        native_info = target.get(f"{PROPERTY_TABLES}/Cell Info")
        if (isinstance(native, h5py.Dataset) and native.shape == values.shape
                and native.dtype == values.dtype
                and isinstance(native_info, h5py.Dataset)):
            terminals = _terminal_cell_rows(native_info[()], values.shape[0])
            if terminals is not None and written_cell_info is not None:
                written_terminals = _terminal_cell_rows(written_cell_info, values.shape[0])
                terminals = (terminals & written_terminals) if written_terminals is not None else None
            if terminals:
                # Preserve native surface-area overflow only on reach-cell terminal rows.
                terminal_mask = np.zeros(values.shape[0], dtype=bool)
                terminal_mask[sorted(terminals)] = True
                matching_overflow = terminal_mask & np.isposinf(values[:, 2]) & np.isposinf(native[:, 2])
                nonfinite[:, 2] &= ~matching_overflow
    _check(not np.any(nonfinite), f"{name}: non-finite values")


def validate(manifest: dict, t: dict[str, np.ndarray], target: h5py.File) -> list[str]:
    n = manifest["section_count"]
    written_cell_info = t.get(f"{PROPERTY_TABLES}/Cell Info")
    for name, a in t.items():
        if a.dtype.kind == "f":
            _check_finite_table(name, a, target, written_cell_info)
    ratings = storage_rating_entries(manifest)
    if ratings:
        authored = target[STRUCTURE_ATTRIBUTES][()]
        for group, metadata in ratings:
            values = t[f"{group}/Values"]
            counts = _packed(t[f"{group}/Info"], values.shape[0], "Storage rating Info")
            _check(len(counts) == 51 and counts[0] == 50, "unexpected storage rating dimensions")
            matching = [row for row in authored if row["Type"].strip() == b"Connection"
                        and row["Connection"].strip() == metadata["name"].encode()]
            _check(len(matching) == 1 and
                   matching[0]["Last Edited"].strip() == metadata["edited"].encode() and
                   matching[0]["SNN ID"] == metadata["structure_node"],
                   "storage rating family identity differs from authored structure attributes")
            _check(bool(np.all(values[:, 0] >= 0)), "negative storage rating discharge")
    for stem, cols in (("XSEC", 23), ("Cell", 3), ("Junction Cell", 3)):
        info = t.get(f"{PROPERTY_TABLES}/{stem} Info")
        if info is None:
            continue
        values = t[f"{PROPERTY_TABLES}/{stem} Value"]
        counts = _packed(info, values.shape[0], f"{stem} Info")
        owner = np.repeat(np.arange(counts.size), counts)
        same = owner[1:] == owner[:-1]
        _check(bool(np.all(np.diff(values[:, 0].astype(np.float64))[same] > 0)),
               f"{stem} Value: elevations must strictly increase within a table")
    xsec = t[f"{PROPERTY_TABLES}/XSEC Info"]
    inline_count = manifest.get("inline_count", 0)
    _check(type(inline_count) is int and inline_count >= 0, "invalid inline structure count")
    _check(xsec.shape[0] == n + inline_count, "XSEC Info: one row per section and inline structure")
    info = t[f"{FLOW}/Info"]
    _check(info.shape[0] == n, "Flow Distribution Info: one row per section")
    # Native uses its own elevation grid for flow distribution and appends one padding row.
    waters = t[f"{FLOW}/Water Surface"]
    _packed(info[:, :2], waters.shape[0] - 1, "Flow Distribution Info")
    _check(bool(np.all(waters[-1] == 0)), "Flow Distribution Water Surface: invalid padding row")
    width = int(manifest["slice_width"])
    _check(bool(np.all((info[:, 2] >= 1) & (info[:, 2] <= width))), "slice counts outside the width")
    for s in SLICES:
        slices = t[f"{FLOW}/{s}"]
        _check(slices.shape == (waters.shape[0], width), f"{s}: shape")
        _check(bool(np.all(slices[-1] == 0)), f"{s}: invalid padding row")
    return ["inventory, dtypes and shapes", "finite values or matching native reach-cell surface-area overflow",
            "packed tables contiguous", "table elevations strictly increasing", "flow-distribution padding row"]


def dataset_digest(obj: h5py.Dataset) -> str:
    a = obj[()]
    b = a.tobytes() if isinstance(a, np.ndarray) else repr(a).encode()
    return hashlib.sha256(str(obj.dtype).encode() + str(obj.shape).encode() + b).hexdigest()


def dataset_hashes(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    with h5py.File(path, "r") as f:
        f.visititems(lambda n, o: out.__setitem__(n, dataset_digest(o)) if isinstance(o, h5py.Dataset) else None)
    return out


def section_ids(f: h5py.File) -> list[str]:
    a = f[f"{XS}/Attributes"][()]
    dec = lambda v: v.decode("ascii", "replace").strip()
    return [f"{dec(r)}, {dec(c)} ({dec(s)})" for r, c, s in zip(a["River"], a["Reach"], a["RS"])]


def input_datatype(tid) -> str | dict:
    kind = tid.get_class()
    if kind == h5py.h5t.COMPOUND:
        return {
            "size": tid.get_size(),
            "fields": {
                tid.get_member_name(i).decode(): [
                    tid.get_member_offset(i), input_datatype(tid.get_member_type(i))
                ]
                for i in range(tid.get_nmembers())
            },
        }
    if kind == h5py.h5t.ARRAY:
        return {"dimensions": list(tid.get_array_dims()), "base": input_datatype(tid.get_super())}
    if kind == h5py.h5t.STRING and not tid.is_variable_str():
        padding = {
            h5py.h5t.STR_NULLTERM: "null-terminate",
            h5py.h5t.STR_NULLPAD: "null-pad",
            h5py.h5t.STR_SPACEPAD: "space-pad",
        }
        return {"size": tid.get_size(), "padding": padding[tid.get_strpad()]}
    if kind in (h5py.h5t.INTEGER, h5py.h5t.FLOAT):
        return tid.dtype.str
    raise ValueError(f"unsupported authored HDF datatype class {kind}")


def input_fingerprint(d: h5py.Dataset | None) -> dict | None:
    if d is None:
        return None
    return {
        "shape": list(d.shape),
        "datatype": input_datatype(d.id.get_type()),
        "sha256": hashlib.sha256(raw_read(d)).hexdigest(),
    }


def check_source_inputs(f: h5py.File, manifest: dict, role: str) -> None:
    recorded = manifest.get("source_inputs")
    authored = AUTHORED + (BRIDGE_AUTHORED if bridge_specs(manifest) else ())
    _check(isinstance(recorded, dict) and "units_system" in recorded
           and isinstance(recorded.get("datasets"), dict),
           "bundle is missing authored input fingerprints; regenerate the bundle")
    paths = set(authored)
    if not storage_rating_entries(manifest) and CULVERT_ATTRIBUTES not in recorded["datasets"]:
        paths.remove(CULVERT_ATTRIBUTES)
    _check(recorded["datasets"].keys() == paths,
           "bundle is missing authored input fingerprints; regenerate the bundle")
    units = f.attrs.get("Units System")
    if isinstance(units, bytes):
        units = units.decode()
    _check((str(units).strip() if units is not None else None) == recorded["units_system"],
           f"{role}: Units System differs from the bundle-time inputs")
    for name in sorted(paths):
        _check(input_fingerprint(f.get(name)) == recorded["datasets"][name],
               f"{role}: {name} differs from the bundle-time inputs")


def check_target(
    f: h5py.File, manifest: dict, source: Path | None,
    connectivity: dict[str, np.ndarray] | None = None,
    *, retain_connectivity: bool = False,
) -> list[str]:
    checks = []
    _check(PRODUCER_ATTRIBUTE not in f.attrs,
           f"1D write-back requires a native HEC-RAS geometry; found {PRODUCER_ATTRIBUTE!r}")
    fv = f.attrs.get("File Version", b"")
    fv = fv.decode() if isinstance(fv, bytes) else str(fv)
    _check(fv == FILE_VERSION, f"root File Version {fv!r} != {FILE_VERSION!r}")
    _check(section_ids(f) == manifest["sections"], "the target's cross sections differ from the bundle's")
    checks.append("file version and section identifiers")
    inline_count = manifest.get("inline_count", 0)
    structures = f.get(STRUCTURE_ATTRIBUTES)
    target_inline_count = (
        np.count_nonzero(np.char.strip(structures["Type"]) == b"Inline")
        if structures is not None and "Type" in (structures.dtype.names or ())
        else 0
    )
    _check(target_inline_count == inline_count, "the target's inline structure count differs from the bundle's")
    expected_rating_names = {meta["name"] for _, meta in storage_rating_entries(manifest)} | {
        spec["structure"] for spec in bridge_specs(manifest)
    }
    if inline_count:
        families = f.get(STRUCTURE_TABLES)
        _check(families is None or (isinstance(families, h5py.Group) and set(families).issubset(expected_rating_names)),
               "the target has structure rating tables")
    gp = f.get(GEOM_PREPROCESS)
    if manifest.get("connectivity") is None:
        _check(gp is not None and all(g in gp for g in RETAINED_GROUPS),
               "the target lacks native 1D connectivity tables (Geometry/GeomPreprocess); preprocess it natively once")
        checks.append("native connectivity tables present and retained")
    else:
        if retain_connectivity:
            _check(gp is not None and "XSEC Properties" in gp,
                   "the target lacks Geometry/GeomPreprocess/XSEC Properties")
        checks.append("native connectivity verified against the bundle" if retain_connectivity
                      else "connectivity tables replaced from the bundle")
    ics = f.get(XSEC_PROPERTIES)
    if ics is not None and "ICS" in ics.attrs:
        _check(int(ics.attrs["ICS"]) == manifest["section_count"], "XSEC Properties ICS != section count")
    if manifest["section_count"] != len(manifest["sections"]):
        # The authored identities alone cannot distinguish two plans that
        # insert an equal number of auxiliary sections at different gages.
        node_path = f"{GEOM_PREPROCESS}/Node Info/Node Attributes"
        expected_nodes = (connectivity or {}).get(node_path)
        _check(
            expected_nodes is not None,
            "the bundle lacks compiled auxiliary cross-section connectivity",
        )
        native_nodes = f.get(node_path)
        if native_nodes is not None:
            _check(
                raw_read(native_nodes) == expected_nodes.tobytes(),
                "the target's native auxiliary cross-section layout differs from the bundle's",
            )
            checks.append("native auxiliary cross-section layout matches the bundle")
        else:
            _check(
                manifest.get("connectivity") is not None and not retain_connectivity,
                "the target lacks native auxiliary cross-section connectivity (Node Info/Node Attributes)",
            )
            if source is not None:
                with h5py.File(source, "r") as s:
                    source_nodes = s.get(node_path)
                    if source_nodes is not None:
                        _check(
                            raw_read(source_nodes) == expected_nodes.tobytes(),
                            "the source's native auxiliary cross-section layout differs from the bundle's",
                        )
            checks.append(
                "stripped target auxiliary cross-section layout will be reconstructed from bundle"
            )
    if source is not None:
        with h5py.File(source, "r") as s:
            check_source_inputs(s, manifest, "source")
        checks.append("live source matches the bundle-time authored inputs")
    check_source_inputs(f, manifest, "target")
    checks.append("target matches the bundle-time authored inputs")
    return checks


def create_attr(obj, name: str, value) -> None:
    """A native 7.0.2 string attribute: fixed size, space-padded."""
    a = np.asarray(value)
    size = a.dtype.itemsize
    a = np.array([v.ljust(size, b" ") for v in a.ravel()], dtype=f"S{size}").reshape(a.shape)
    tid = h5py.h5t.C_S1.copy()
    tid.set_size(size)
    tid.set_strpad(h5py.h5t.STR_SPACEPAD)
    space = h5py.h5s.create(h5py.h5s.SCALAR) if a.ndim == 0 else h5py.h5s.create_simple(a.shape)
    aid = h5py.h5a.create(obj.id, name.encode(), tid, space)
    aid.write(np.ascontiguousarray(a), mtype=tid)


def storage_rating_attributes(group: str, metadata: dict, arrays: dict[str, np.ndarray], default_curve_number: int = 1) -> dict:
    info = arrays[f"{group}/Info"]
    return {
        "Edited Date/Time": np.asarray(metadata["edited"].encode(), dtype="S18"),
        "Encroachment": np.asarray(b"False", dtype="S5"),
        "Free Flow points": np.int32(info[0, 1]),
        "IB Curve Number": np.int32(metadata.get("curve_number", default_curve_number)),
        "Max number Submerged points": np.int32(info[1:, 1].max()),
        "Number Curves": np.int32(info.shape[0]),
        "SSN ID": np.int32(metadata["structure_node"]),
        "Total number points": np.int32(arrays[f"{group}/Values"].shape[0]),
    }


def write(f: h5py.File, manifest: dict, arrays: dict[str, np.ndarray]) -> None:
    n = manifest["section_count"]
    for name, a in sorted(arrays.items()):
        group, leaf = name.rsplit("/", 1)
        g = f.require_group(group)
        if leaf in g:
            del g[leaf]
        spec = layout(name, a.shape, n)
        kw = {"dtype": a.dtype.newbyteorder("<")}
        if spec["chunks"] is not None:
            kw.update(chunks=spec["chunks"], maxshape=spec["maxshape"], compression="gzip",
                      compression_opts=spec["compression"])
        d = g.create_dataset(leaf, shape=a.shape, **kw)
        if spec["chunks"] is not None and spec["chunks"][0] == 1:
            # One-row chunks: compress each row here (zlib, the deflate filter's stream format)
            # and store it directly, which avoids the filter pipeline's per-chunk setup.
            raw = np.ascontiguousarray(a, dtype=a.dtype.newbyteorder("<")).tobytes()
            row = len(raw) // max(a.shape[0], 1)
            for i in range(a.shape[0]):
                d.id.write_direct_chunk((i,) + (0,) * (a.ndim - 1),
                                        zlib.compress(raw[i * row:(i + 1) * row], spec["compression"]))
        else:
            d[...] = a
        for attr, value in spec["attrs"]:
            create_attr(d, attr, value)
    props = f[XSEC_PROPERTIES]
    if "ICS" in props.attrs:
        del props.attrs["ICS"]
    props.attrs.create("ICS", np.int32(n))
    ratings = storage_rating_entries(manifest)
    bridges = bridge_specs(manifest)
    if manifest.get("inline_count", 0) and not ratings and not bridges:
        families = f.require_group(STRUCTURE_TABLES)
        families.attrs["NRCF"] = np.int32(0)
    if ratings:
        parent = f.require_group(STRUCTURE_TABLES)
        expected = {meta["name"] for _, meta in ratings} | {b["structure"] for b in bridges}
        _check(set(parent) <= expected, "unexpected additional structure rating family")
        parent.attrs["NRCF"] = np.int32(len(expected))
        for idx, (group, metadata) in enumerate(ratings):
            family = f[group]
            for attr, value in storage_rating_attributes(group, metadata, arrays, idx + 1).items():
                if attr in family.attrs:
                    del family.attrs[attr]
                if np.asarray(value).dtype.kind == "S":
                    create_attr(family, attr, value)
                else:
                    family.attrs.create(attr, value)
    if manifest.get("corrections"):
        f.attrs[CORRECTIONS_ATTRIBUTE] = np.bytes_(";".join(c["id"] for c in manifest["corrections"]))


def bridge_specs(manifest: dict) -> list[dict]:
    if manifest.get("bridges"):
        return list(manifest["bridges"])
    return [manifest["bridge"]] if manifest.get("bridge") is not None else []


def load_bridges(bundle: Path, manifest: dict, conn_arrays: dict) -> list[tuple]:
    specs = bridge_specs(manifest)
    if not specs:
        return []
    ibcix = conn_arrays[f"{GEOM_PREPROCESS}/IBC_CON/IBCIX"]
    node2nrc = conn_arrays[f"{GEOM_PREPROCESS}/NODE2ICS/NODE2NRC"]
    node2ibc = conn_arrays[f"{GEOM_PREPROCESS}/NODE2ICS/NODE2IBC"]
    loaded = []
    for spec in specs:
        name = spec["structure"]
        _check(isinstance(name, str) and name and "/" not in name and "\x00" not in name
               and name not in {".", ".."}, "invalid bridge group")
        snn = int(spec["solver_station"])
        ib_num = int(spec["internal_boundary"])
        _check(1 <= snn <= len(node2nrc) and int(node2nrc[snn - 1]) == ib_num and ib_num > 0,
               f"bridge {name} internal_boundary {ib_num} differs from NODE2ICS/NODE2NRC[{snn - 1}]")
        ibc_rec = int(node2ibc[snn - 1]) if 1 <= snn <= len(node2ibc) else 0
        ibcix_flat = ibcix.ravel()
        _check(1 <= ibc_rec <= len(ibcix_flat) and int(ibcix_flat[ibc_rec - 1]) == ib_num,
               f"bridge {name} internal_boundary {ib_num} does not match IBC_CON/IBCIX for NODE2IBC={ibc_rec}")
        packed = []
        for leaf, dtype in (("info", "<i4"), ("values", "<f4")):
            dataset = spec[leaf]
            _check(dataset["file"].endswith(f"-{leaf}.bin") and dataset["dtype"] == dtype,
                   f"invalid bridge {leaf} file or type")
            shape = tuple(dataset["shape"])
            _check(len(shape) == 2 and type(shape[0]) is int and shape[0] > 0 and shape[1] == 2,
                   f"invalid bridge {leaf} shape")
            packed.append(np.fromfile(bundle / dataset["file"], dtype=dtype).reshape(shape))
        info, values = packed
        _check(info.shape[0] >= 2 and np.isfinite(values).all(), "incomplete bridge family")
        _packed(info, values.shape[0], "bridge Info")
        loaded.append((spec, info, values))
    return loaded


def write_bridges(f: h5py.File, manifest: dict, families: list[tuple]) -> dict:
    if not families:
        return {}
    rows_by_name = {
        r["Groupname"].decode().strip(): r
        for r in f[STRUCTURE_ATTRIBUTES][:]
        if r["Type"].strip() == b"Bridge"
    }
    group = f.require_group(STRUCTURE_TABLES)
    ratings = storage_rating_entries(manifest)
    expected = {meta["name"] for _, meta in ratings} | {spec["structure"] for spec, _, _ in families}
    _check(set(group) <= expected, "unexpected structure rating family in target")
    group.attrs["NRCF"] = np.int32(len(expected))
    written = {}
    for spec, info, values in families:
        name = spec["structure"]
        _check(name in rows_by_name, f"bridge family {name!r} has no authored Bridge row")
        row = rows_by_name[name]
        _check(int(row["SNN ID"]) == int(spec["solver_station"]),
               f"bridge {name!r} SSN ID {spec['solver_station']} != authored SNN ID {int(row['SNN ID'])}")
        if name in group:
            del group[name]
        table = group.create_group(name)
        for leaf, array in (("Info", info), ("Values", values)):
            table.create_dataset(leaf, data=array)
        edited_date = row["Last Edited"].strip()
        for key, val, dtype in (
            ("Edited Date/Time", edited_date, "S18"),
            ("Friction Slope Method", b"Average Conveyance", "S18"),
            ("Encroachment", b"False", "S5"),
        ):
            create_attr(table, key, np.array(val, dtype=dtype))
        for key, val in (
            ("Free Flow points", info[0, 1]),
            ("IB Curve Number", spec["internal_boundary"]),
            ("Max number Submerged points", info[1:, 1].max()),
            ("Number Curves", len(info)),
            ("SSN ID", spec["solver_station"]),
            ("Total number points", len(values)),
        ):
            table.attrs[key] = np.int32(val)
        written[f"{table.name.lstrip('/')}/Info"] = info
        written[f"{table.name.lstrip('/')}/Values"] = values
    return written


def check_bridge_plan(spec: dict) -> None:
    plan = spec.get("plan")
    _check(isinstance(plan, dict) and isinstance(plan.get("path"), str)
           and isinstance(plan.get("sha256"), str),
           "bridge bundle is missing the qualified plan fingerprint; regenerate the bundle")
    path = Path(plan["path"])
    _check(path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == plan["sha256"],
           "qualified bridge plan differs from the bundle-time input; regenerate the bundle")


def write_back(target: Path, bundle: Path, output: Path, check_source: bool = True) -> dict:
    manifest, arrays = load_bundle(bundle)
    conn, conn_arrays = load_connectivity(bundle, manifest)
    bridges = load_bridges(bundle, manifest, conn_arrays)
    for spec, _, _ in bridges:
        check_bridge_plan(spec)
    bridge_arrays = {}
    if output.exists():
        raise FileExistsError(output)
    source = Path(manifest["geometry_hdf"]) if check_source else None
    if source is not None and not source.exists():
        raise FileNotFoundError(f"bundle source {source} is gone; pass --no-source-check to skip")
    rec: dict = {"target": str(target), "bundle": str(bundle), "output": str(output),
                 "source": str(source) if source else None, "power_body": manifest["power_body"],
                 "corrections": [c["id"] for c in manifest.get("corrections") or []]}
    with h5py.File(target, "r") as f:
        rec["target_checks"] = check_target(f, manifest, source, conn_arrays)
        rec["validation"] = validate(manifest, arrays, f)
    before = dataset_hashes(target)
    fd, tmp = tempfile.mkstemp(prefix=output.name + ".", suffix=".tmp", dir=output.parent)
    os.close(fd)
    tmp = Path(tmp)
    try:
        shutil.copyfile(target, tmp)
        with h5py.File(tmp, "r+") as f:
            check_source_inputs(f, manifest, "staged target")
            write(f, manifest, arrays)
            if conn:
                write_connectivity(f, conn, conn_arrays)
            if bridges:
                bridge_arrays = write_bridges(f, manifest, bridges)
        with h5py.File(tmp, "r") as f:
            ratings = storage_rating_entries(manifest)
            if manifest.get("inline_count", 0) and not ratings and not bridges:
                families = f[STRUCTURE_TABLES]
                if len(families) or families.attrs["NRCF"] != np.int32(0):
                    raise RuntimeError("empty structure rating-family group failed readback")
            if ratings or bridges:
                expected_nrcf = len(ratings) + len(bridges)
                if f[STRUCTURE_TABLES].attrs["NRCF"] != np.int32(expected_nrcf):
                    raise RuntimeError("structure rating family count failed readback")
                for idx, (group, metadata) in enumerate(ratings):
                    family = f[group]
                    expected = storage_rating_attributes(group, metadata, arrays, idx + 1)
                    for attr, value in expected.items():
                        if family.attrs[attr] != value:
                            raise RuntimeError(f"{group}@{attr} failed readback")
            for name, a in (arrays | bridge_arrays).items():
                d = f[name]
                if d.shape != a.shape or d[()].tobytes() != a.astype(d.dtype).tobytes():
                    raise RuntimeError(f"{name} failed exact readback")
            for name, a in conn_arrays.items():
                d = f[name]
                if d.shape != a.shape or raw_read(d) != a.tobytes():
                    raise RuntimeError(f"{name} failed exact readback")
            for group, attr, value in conn.get("attributes", []):
                if int(f[group].attrs[attr]) != value:
                    raise RuntimeError(f"{group}@{attr} failed readback")
        after = dataset_hashes(tmp)
        changed = sorted(k for k in before.keys() | after.keys() if before.get(k) != after.get(k))
        untouched = [k for k in changed if k not in arrays and k not in conn_arrays and k not in bridge_arrays]
        if untouched:
            raise RuntimeError(f"datasets outside the bundle changed: {untouched[:5]}")
        with open(output, "xb") as out, open(tmp, "rb") as src:
            shutil.copyfileobj(src, out, 1 << 20)
    finally:
        tmp.unlink(missing_ok=True)
    rec["datasets_written"] = sorted(arrays) + sorted(conn_arrays) + sorted(bridge_arrays)
    rec["connectivity_groups_replaced"] = conn.get("groups", [])
    rec["datasets_changed_values"] = changed
    rec["datasets_tracked"] = len(after)
    digest = hashlib.sha256()
    with open(output, "rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    rec["output_sha256"] = digest.hexdigest()
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("target", type=Path, help="geometry or plan HDF, opened read-only")
    ap.add_argument("bundle", type=Path)
    ap.add_argument("output", type=Path, help="new HDF to create (must not exist)")
    ap.add_argument("--receipt", type=Path)
    ap.add_argument("--no-source-check", action="store_true",
                    help="skip checking the live source (the target must still match the bundle)")
    args = ap.parse_args()
    rec = write_back(args.target, args.bundle, args.output, check_source=not args.no_source_check)
    text = json.dumps(rec, indent=2)
    if args.receipt:
        args.receipt.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    sys.exit(main())
