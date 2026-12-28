"""Guarded write-back of Rust Stage 2, 3 and 4 products into a staged HEC-RAS 6.6 (2D), 7.0.1 or 7.0.2 ``.g##.hdf``.

The bundle comes from ``ras-preprocess all --out <bundle>`` or
``cargo run --release -p ras-commander-fast-preprocess-stage4 --example emit_products``
(``manifest.json`` plus one raw little-endian file per dataset). The writer extends the
workstream A guarded pattern (``scripts/solver_handoff.py``) from four face datasets to every
Stage 2-4 product and qualified geometry-level datasets (storage-area polygon areas and Manning's n regions):

1. preconditions: exact root ``File Version`` in ``SUPPORTED_FILE_VERSIONS`` matching the bundle's
   ``file_version`` (when present), ``Complete Geometry=True``, every target dataset already exists
   with the same dtype; a dataset whose row count changes is resized only when its HDF ``maxshape``
   allows it (no dataset is ever re-created); storage-area polygon inputs match the bundle's
   recorded SHA-256 fingerprint before writing ``Polygon Area``;
2. engine attributes in the manifest (tolerances, ``Manning's n``, ``Multiple Face Mann n``,
   ``Composite LC``) must equal the file's area attributes, because the writer never changes
   attributes (no cache, hash or date attribute is touched);
3. our own validation, because HEC-RAS accepts any table without checking it:
   finite, positive cell n; finite family parameters and classification indices >= -1;
   face tables contiguous, finite, non-negative, strictly increasing elevations, minimum =
   first row; cell tables contiguous, ghost cells (count 0) and only they have a NaN minimum,
   strictly increasing elevations, volumes starting at 0 and non-decreasing, minimum = first
   elevation, finite surface areas, positive for real cells; and the cross-stage rule that every real cell's
   minimum is at most each adjacent face's minimum (the native base clamp);
4. per-target exclusive lock file, unique pre-writeback backup, writes into a staged sibling copy
   that keep layout, filters and attributes, exact byte readback and untouched-dataset verification
   on the staged copy, optional mtime restore, and atomic ``os.replace`` onto the target only after
   every check succeeds;
5. the root attribute ``ras-commander Corrections`` (the ``;``-separated ids of the manifest's
   ``corrections``) when the bundle was made with an opt-in correction of a native defect that
   changed the output (e.g. ``--correct-rotated-ellipse-crossings``, defect W-1), so the file
   says it differs from native HEC-RAS output. It is the only attribute the writer ever adds,
   and it is never written for native-equivalent bundles (``corrections`` empty or absent);
6. a receipt: per-dataset "written equals what was there", the SHA-256 of every dataset in
   the file before and after (so untouched datasets are proven untouched), and the file
   SHA-256 before and after.

Usage::

    python scripts/hdf_writeback.py <staged g.hdf> <bundle dir> [--structure-bundle DIR] [--receipt r.json] [--keep-mtime]

For a mixed bundle, the 1D and 2D hydraulic tables are applied together. Compiled
1D connectivity and the lateral weir map must match the completed geometry.
Never point it at an original project folder.
"""
from __future__ import annotations

import argparse
import ast
import contextlib
import hashlib
import json
import os
import shutil
import uuid
from pathlib import Path

import h5py
import numpy as np

FILE_VERSION = "HEC-RAS 7.0.1 June 2026"
LEGACY_66 = "HEC-RAS 6.6 September 2024"
SUPPORTED_FILE_VERSIONS = {
    LEGACY_66,
    FILE_VERSION,
    "HEC-RAS 7.0.2 October 2026",
}
STORAGE_GROUP = "Geometry/Storage Areas"
STORAGE_POLYGON_AREA = f"{STORAGE_GROUP}/Polygon Area"
STORAGE_INFILTRATION_COLUMNS = {
    "InfiltrationDeficitConstantLoss": {"Initial Deficit", "Maximum Deficit", "Potential Percolation Rate"},
    "InfiltrationGreenAmpt": {
        "Wetting Front Suction", "Saturated Hydraulic Conductivity", "Initial Soil Water Content",
        "Saturated Soil Water Content", "Residual Soil Water Content", "Pore Size Distribution Index",
    },
    "InfiltrationSCSCurveNumber": {"Curve Number", "Abstraction Ratio", "Minimum Infiltration Rate"},
}
SPIRAL_FACTOR = "Spiral Intensity Source Factor"
STORAGE_ASSOCIATION_COLUMNS = {
    "Infiltration": set().union(*STORAGE_INFILTRATION_COLUMNS.values()),
    "Percent Impervious": {"ManningsN", "Percent Impervious", SPIRAL_FACTOR},
}
STORAGE_CLASSIFICATION_COLUMNS = {
    "Classification Info", "Classification Value IDs", "Classification Value Fractions",
}
STORAGE_ASSOCIATION_DATASETS = frozenset(
    f"{STORAGE_GROUP}/{family}/{column}"
    for family, columns in STORAGE_ASSOCIATION_COLUMNS.items()
    for column in columns | STORAGE_CLASSIFICATION_COLUMNS | {"Properties"}
)
STORAGE_POLYGON_INPUTS = (
    ("Geometry/Storage Areas/Polygon Info", "<i4"),
    ("Geometry/Storage Areas/Polygon Parts", "<i4"),
    ("Geometry/Storage Areas/Polygon Points", "<f8"),
)
LAND_COVER_GROUP = "Geometry/Land Cover (Manning's n)"
LAND_COVER_DATASETS = frozenset({
    f"{LAND_COVER_GROUP}/Attributes",
    f"{LAND_COVER_GROUP}/Calibration Table",
    f"{LAND_COVER_GROUP}/External Faces",
    f"{LAND_COVER_GROUP}/Internal Cells",
    f"{LAND_COVER_GROUP}/Internal Faces",
    f"{LAND_COVER_GROUP}/Polygon Info",
    f"{LAND_COVER_GROUP}/Polygon Parts",
    f"{LAND_COVER_GROUP}/Polygon Points",
})
SUPPORTED_GEOMETRY_DATASETS = (
    frozenset({STORAGE_POLYGON_AREA}) | LAND_COVER_DATASETS | STORAGE_ASSOCIATION_DATASETS
)
CORRECTIONS_ATTRIBUTE = "ras-commander Corrections"
WEIR_CONNECTIVITY = "Geometry/Structures/Default Weir Connectivity"
REGION_GROUP = "Geometry/Land Cover (Manning's n)"
REGION_DATASETS = {
    "Attributes", "Calibration Table", "External Faces", "Internal Cells", "Internal Faces",
    "Polygon Info", "Polygon Parts", "Polygon Points",
}


def _parse_dtype(spec: str) -> np.dtype:
    s = spec.strip()
    if s.startswith("["):
        return np.dtype(ast.literal_eval(s))
    return np.dtype(s)


def _dtype_compatible(actual: np.dtype, expected: np.dtype) -> bool:
    if actual.names is not None or expected.names is not None:
        if actual.names != expected.names:
            return False
        return all(
            actual.fields[n][0].newbyteorder("=") == expected.fields[n][0].newbyteorder("=")
            for n in actual.names
        )
    return actual.newbyteorder("=") == expected.newbyteorder("=")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def dataset_hashes(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                a = obj[()]
                b = a.tobytes() if isinstance(a, np.ndarray) else repr(a).encode()
                out[name] = hashlib.sha256(str(obj.dtype).encode() + str(obj.shape).encode() + b).hexdigest()
        f.visititems(visit)
    return out


def load_bundle(bundle: Path) -> tuple[dict, dict[tuple[str, str], np.ndarray]]:
    m = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    arrays = {}
    for e in m["datasets"]:
        a = np.fromfile(bundle / e["file"], dtype=np.dtype(e["dtype"]))
        arrays[(e["area"], e["dataset"])] = a.reshape(e["shape"])
    return m, arrays


def load_geometry_datasets(bundle: Path, manifest: dict) -> dict[str, np.ndarray]:
    """Load supported geometry-level datasets (Storage Areas and Land Cover regions) from the bundle."""
    out: dict[str, np.ndarray] = {}
    for e in manifest.get("geometry_datasets") or []:
        path = e.get("dataset")
        if path not in SUPPORTED_GEOMETRY_DATASETS:
            continue
        if path in out:
            raise ValueError(f"duplicate geometry dataset: {path}")
        a = np.fromfile(bundle / e["file"], dtype=_parse_dtype(e["dtype"]))
        out[path] = a.reshape(e["shape"])
    return out


def _geometry_dataset_meta(manifest: dict) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for e in manifest.get("geometry_datasets") or []:
        path = e.get("dataset")
        if path:
            out[path] = e
    return out


def storage_polygon_inputs_sha256(f: h5py.File) -> str:
    """Canonical SHA-256 of Storage Areas polygon inputs, matching Rust `polygon_inputs_sha256`."""
    h = hashlib.sha256()
    for path, dtype_str in STORAGE_POLYGON_INPUTS:
        if path not in f:
            raise ValueError(f"{path} does not exist; cannot verify Storage Areas polygon inputs")
        d = f[path]
        shape_csv = ",".join(str(dim) for dim in d.shape)
        h.update(f"{path}:{shape_csv}:{dtype_str}\n".encode("utf-8"))
        h.update(np.asarray(d[()], dtype=np.dtype(dtype_str)).tobytes())
    return h.hexdigest()


@contextlib.contextmanager
def _writeback_lock(g_hdf: Path):
    """Acquire an exclusive sibling lock file so concurrent write-backs fail fast."""
    lock_path = g_hdf.with_name(f".{g_hdf.name}.writeback.lock")
    try:
        fd = os.open(str(lock_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as exc:
        raise RuntimeError(
            f"write-back already in progress for {g_hdf} (lock file exists: {lock_path})"
        ) from exc
    try:
        try:
            os.write(fd, f"pid={os.getpid()}\n".encode("ascii"))
        finally:
            os.close(fd)
        yield lock_path
    finally:
        lock_path.unlink(missing_ok=True)


class ValidationError(ValueError):
    pass


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ValidationError(msg)


def _packed(info: np.ndarray, rows: int, what: str, allow_zero: bool) -> tuple[np.ndarray, np.ndarray]:
    _check(info.ndim == 2 and info.shape[1] == 2, f"{what} Info must be [n, 2]")
    starts, counts = info[:, 0].astype(np.int64), info[:, 1].astype(np.int64)
    _check(bool(np.all(counts >= (0 if allow_zero else 1))), f"{what} Info has invalid counts")
    _check(np.array_equal(starts, np.concatenate(([0], np.cumsum(counts[:-1])))), f"{what} Info is not contiguous")
    _check(int(counts.sum()) == rows, f"{what} Info does not cover Values exactly")
    return starts, counts


def _strictly_increasing(z: np.ndarray, counts: np.ndarray, what: str) -> None:
    owner = np.repeat(np.arange(counts.size), counts)
    same = owner[1:] == owner[:-1]
    _check(bool(np.all(np.diff(z.astype(np.float64))[same] > 0)), f"{what}: elevations must strictly increase")


def validate_area(area: str, t: dict[str, np.ndarray], g: h5py.Group) -> list[str]:
    """Raise ValidationError on the first violated rule; return the rules checked."""
    checked = []
    n_cells = g["Cells Face and Orientation Info"].shape[0]
    n_faces = g["Faces FacePoint Indexes"].shape[0]
    if "Cells Center Manning's n" in t:
        n = t["Cells Center Manning's n"]
        _check(n.shape == (n_cells,), "Cells Center Manning's n: one value per cell")
        _check(bool(np.all(np.isfinite(n) & (n > 0))), "Cells Center Manning's n must be finite and positive")
        checked.append("stage2 cell n finite positive")
    for k, v in t.items():
        if "/" not in k:
            continue
        if k.endswith("Classifications"):
            _check(bool(np.all(v >= -1)), f"{k}: class indices must be >= -1")
            want = n_faces if k.endswith("Face Center Classifications") else None
            if want is not None:
                _check(v.shape == (want,), f"{k}: one value per face")
        else:
            _check(bool(np.all(np.isfinite(v))), f"{k}: values must be finite")
    if any("/" in k for k in t):
        checked.append("stage2 family parameters finite, classes >= -1")
    if "Faces Area Elevation Info" in t:
        info, vals = t["Faces Area Elevation Info"], t["Faces Area Elevation Values"]
        _check(info.shape == (n_faces, 2) and vals.ndim == 2 and vals.shape[1] == 4, "face table shapes")
        starts, counts = _packed(info, vals.shape[0], "Faces Area Elevation", allow_zero=False)
        _check(bool(np.all(np.isfinite(vals)) and np.all(vals[:, 1:] >= 0)), "face Values non-finite or negative")
        _strictly_increasing(vals[:, 0], counts, "Faces Area Elevation Values")
        for k in ("Faces Minimum Elevation", "Faces Low Elevation Centroid"):
            _check(t[k].shape == (n_faces,), f"{k}: one value per face")
        _check(np.array_equal(t["Faces Minimum Elevation"], vals[starts, 0]), "Faces Minimum Elevation != first row")
        checked.append("stage3 face tables")
    if "Cells Volume Elevation Info" in t:
        info, vals = t["Cells Volume Elevation Info"], t["Cells Volume Elevation Values"]
        _check(info.shape == (n_cells, 2) and vals.ndim == 2 and vals.shape[1] == 2, "cell table shapes")
        starts, counts = _packed(info, vals.shape[0], "Cells Volume Elevation", allow_zero=True)
        _check(bool(np.all(np.isfinite(vals))), "cell Values must be finite")
        _strictly_increasing(vals[:, 0], counts, "Cells Volume Elevation Values (elevation)")
        owner = np.repeat(np.arange(n_cells), counts)
        same = owner[1:] == owner[:-1]
        _check(bool(np.all(np.diff(vals[:, 1].astype(np.float64))[same] >= 0)), "cell volumes must not decrease")
        real = counts > 0
        _check(bool(np.all(vals[starts[real], 1] == 0)), "cell volume curves must start at 0")
        cmin = t["Cells Minimum Elevation"]
        _check(cmin.shape == (n_cells,), "Cells Minimum Elevation: one value per cell")
        _check(bool(np.all(np.isnan(cmin[~real]))), "ghost cells (empty curve) must have a NaN minimum")
        _check(np.array_equal(cmin[real], vals[starts[real], 0]), "Cells Minimum Elevation != first curve elevation")
        sa = t["Cells Surface Area"]
        _check(sa.shape == (n_cells,) and bool(np.all(np.isfinite(sa))), "Cells Surface Area must be finite")
        # Ghost cells are degenerate rings (native areas of about +-2e-13); real cells must be positive.
        _check(bool(np.all(sa[real] > 0)), "real cells must have a positive surface area")
        checked.append("stage4 cell tables")
        fmin = t.get("Faces Minimum Elevation")
        if fmin is None:
            fmin = g["Faces Minimum Elevation"][()]
        cfi = g["Cells Face and Orientation Info"][()]
        cfv = g["Cells Face and Orientation Values"][()]
        cell_of = np.repeat(np.arange(n_cells), cfi[:, 1])
        fm = fmin[cfv[:, 0]].astype(np.float64)
        cm = cmin[cell_of].astype(np.float64)
        ok = np.isnan(fm) | np.isnan(cm) | (cm <= fm)
        _check(bool(np.all(ok)), f"cell minimum above an adjacent face minimum in {int((~ok).sum())} cell-face pairs")
        checked.append("cross-stage cell minimum <= adjacent face minima")
    if "FacePoints Elevation" in t:
        fp = t["FacePoints Elevation"]
        _check(fp.shape == g["FacePoints Coordinate"].shape[:1], "FacePoints Elevation: one value per face point")
        _check(bool(np.all(np.isfinite(fp))), "FacePoints Elevation must be finite")
        checked.append("stage4 face-point elevations")
    return checked


def _association_path(parent: Path, reference: str) -> Path:
    path = Path(reference.strip().replace("\\", "/"))
    return path if path.is_absolute() else Path(os.path.normpath(parent / path))


def _validate_storage_source_graph(
    parent: Path, family: str, reference: str, inputs: dict
) -> str:
    roles = {"reference_file", "layer", "dependency", "raster", "raster_aux"}
    _check(isinstance(inputs, dict) and inputs.keys() in (roles, roles | {"second_dependency"}),
           f"{family}: incomplete storage-area association source graph")
    ref_path = _association_path(parent, reference)
    if not ref_path.is_file():
        basename = reference.replace("\\", "/").rsplit("/", 1)[-1].strip()
        fallback = parent / "External Dependencies" / basename
        if fallback.is_file():
            ref_path = fallback
    layer = ref_path
    if ref_path.suffix.lower() in {".tif", ".tiff", ".img", ".vrt"}:
        hdf = ref_path.with_suffix(".hdf")
        if hdf.is_file():
            layer = hdf

    def bind(role: str, logical: Path | None, record: dict | None) -> Path | None:
        if logical is None:
            _check(record is None, f"{family}: {role} source binding changed")
            return None
        resolved = logical.resolve()
        _check(logical.is_relative_to(parent) and resolved.is_relative_to(parent)
               and resolved.is_file(), f"{family}: missing or external {role} source")
        _check(isinstance(record, dict)
               and record.get("logical") == logical.relative_to(parent).as_posix()
               and record.get("resolved") == resolved.relative_to(parent).as_posix(),
               f"{family}: {role} source binding changed")
        _check(sha256(resolved) == record.get("sha256"),
               f"{family}: {role} storage-area association source changed")
        return resolved

    bind("reference_file", ref_path if ref_path != layer else None, inputs["reference_file"])
    bound_layer = bind("layer", layer, inputs["layer"])
    try:
        with h5py.File(bound_layer, "r") as source:
            dependencies = np.atleast_1d(source.attrs.get("Virtual Dependencies", ()))
            kind = source.attrs.get("LC Type", "")
            kind = (kind.decode() if isinstance(kind, bytes) else str(kind)).strip()
    except OSError as error:
        raise ValidationError(f"{family}: could not read association source {layer}") from error
    expected = {
        "LandCover": 0, "InfiltrationDeficitConstantLoss": 1,
        "InfiltrationGreenAmpt": 1, "InfiltrationSCSCurveNumber": 2,
    }
    _check(dependencies.ndim == 1 and len(dependencies) == expected.get(kind),
           f"{family}: unsupported storage-area classification dependencies")
    _check(("second_dependency" in inputs) == (len(dependencies) == 2),
           f"{family}: incomplete second dependency source graph")

    def dependency_path(entry) -> Path:
        _check(isinstance(entry, (str, bytes)), f"{family}: invalid storage-area dependency reference")
        return _association_path(layer.parent, entry.decode() if isinstance(entry, bytes) else entry)

    dependency = dependency_path(dependencies[0]) if len(dependencies) else None
    bind("dependency", dependency, inputs["dependency"])
    raster = (dependency or layer).with_suffix(".tif")
    bind("raster", raster, inputs["raster"])
    aux = raster.with_name(raster.name + ".aux.xml")
    bind("raster_aux", aux if aux.is_file() else None, inputs["raster_aux"])
    if len(dependencies) == 2:
        second = inputs["second_dependency"]
        _check(isinstance(second, dict) and second.keys() == {"layer", "raster", "raster_aux"},
               f"{family}: incomplete second dependency source graph")
        dependency = dependency_path(dependencies[1])
        bind("second dependency", dependency, second["layer"])
        raster = dependency.with_suffix(".tif")
        bind("second raster", raster, second["raster"])
        aux = raster.with_name(raster.name + ".aux.xml")
        bind("second raster_aux", aux if aux.is_file() else None, second["raster_aux"])
    return kind


def validate_storage_associations(
    geom_arrays: dict[str, np.ndarray], f: h5py.File, target: Path, manifest: dict
) -> bool:
    paths = STORAGE_ASSOCIATION_DATASETS.intersection(geom_arrays)
    if not paths:
        return False

    inputs = manifest.get("storage_area_association_inputs") or {}
    _check(not inputs.get("qualification_replay"), "storage-area qualification replay is comparison-only")
    references = inputs.get("references") or {}
    sources = inputs.get("sources") or {}
    families = {path.split("/")[2] for path in paths}
    _check(families == references.keys() == sources.keys(), "storage-area association inputs are incomplete")
    _check(STORAGE_POLYGON_AREA in geom_arrays, "storage-area association bundle is missing Polygon Area")
    geometry = f["Geometry"]
    _check(
        not manifest.get("one_d") and "Cross Sections" not in geometry and "Rivers" not in geometry,
        "1D storage-area associations are comparison-only",
    )
    parent = target.parent.resolve()
    count = f[f"{STORAGE_GROUP}/Attributes"].shape[0]
    for family in families:
        prefix = f"{STORAGE_GROUP}/{family}"
        _check(family not in geometry, f"{prefix}: storage-area parameter calibration is unsupported")
        group = f[prefix]
        attr = f"{family} Filename"
        for owner in (geometry, group):
            ref = owner.attrs.get(attr, "")
            ref = (ref.decode() if isinstance(ref, bytes) else str(ref)).strip()
            _check(ref == references[family], f"{prefix}: association reference changed")
        kind = _validate_storage_source_graph(parent, family, references[family], sources[family])
        if family == "Infiltration":
            parameters = STORAGE_INFILTRATION_COLUMNS.get(kind)
            _check(parameters is not None, f"{prefix}: unsupported infiltration method")
        else:
            _check(kind == "LandCover", f"{prefix}: unsupported classification layer")
            parameters = STORAGE_ASSOCIATION_COLUMNS[family] - {SPIRAL_FACTOR}
        columns = parameters | STORAGE_CLASSIFICATION_COLUMNS
        if "Properties" in group:
            columns = columns | {"Properties"}
        _check(set(group) == columns and {f"{prefix}/{column}" for column in columns} <= paths,
               f"{prefix}: incomplete storage-area association table")
        info = geom_arrays[f"{prefix}/Classification Info"]
        ids = geom_arrays[f"{prefix}/Classification Value IDs"]
        fractions = geom_arrays[f"{prefix}/Classification Value Fractions"]
        _check(info.shape == (count, 2) and ids.ndim == 1 and fractions.shape == ids.shape,
               f"{prefix}: invalid classification table dimensions")
        starts, counts = _packed(info, ids.size, prefix, allow_zero=False)
        _check(bool(np.all(np.isfinite(fractions) & (fractions > 0) & (fractions <= 1))),
               f"{prefix}: invalid classification fractions")
        for start, length in zip(starts, counts):
            stop = start + length
            _check(len(set(ids[start:stop])) == length
                   and abs(fractions[start:stop].sum(dtype=np.float64) - 1.0) < 1e-6,
                   f"{prefix}: invalid classification row")
        for column in parameters:
            values = geom_arrays[f"{prefix}/{column}"]
            _check(values.shape == (count,) and bool(np.all(np.isfinite(values))),
                   f"{prefix}/{column}: invalid parameter table")
    return True


def validate_land_cover_regions(geom_arrays: dict[str, np.ndarray], f: h5py.File) -> list[str]:
    """Check the resulting region group, using the target for tables outside the bundle."""
    if LAND_COVER_DATASETS.isdisjoint(geom_arrays):
        return []

    def table(name: str) -> np.ndarray:
        path = f"{LAND_COVER_GROUP}/{name}"
        if path in geom_arrays:
            return geom_arrays[path]
        _check(path in f, f"{path}: required to validate region write-back")
        return f[path][()]

    attrs = table("Attributes")
    _check(
        attrs.ndim == 1 and attrs.size > 0 and attrs.dtype.names == ("Name", "2D Area Name"),
        "Land Cover Attributes must contain one or more named region rows",
    )
    names = tuple(row["Name"].decode("utf-8") for row in attrs)
    cal = table("Calibration Table")
    _check(
        cal.ndim == 1 and cal.size > 0
        and cal.dtype.names == ("Land Cover Name", "Base Manning's n Value", *names),
        "Land Cover Calibration Table columns must match region names in order",
    )
    for field in cal.dtype.names[1:]:
        _check(not np.any(np.isinf(cal[field])), f"Land Cover Calibration Table: infinite {field}")

    info, parts, points = (table(f"Polygon {kind}") for kind in ("Info", "Parts", "Points"))
    _check(info.shape == (len(attrs), 4), "Land Cover Polygon Info must have one 4-column row per region")
    _check(parts.ndim == 2 and parts.shape[1] == 2, "Land Cover Polygon Parts must be [n, 2]")
    _check(points.ndim == 2 and points.shape[1] == 2 and bool(np.all(np.isfinite(points))),
           "Land Cover Polygon Points must be finite [n, 2]")
    _packed(info[:, :2], len(points), "Land Cover Polygon Points", allow_zero=False)
    _packed(info[:, 2:], len(parts), "Land Cover Polygon Parts", allow_zero=False)
    for _, count, first, n_parts in info:
        _packed(parts[first:first + n_parts], int(count), "Land Cover Polygon Part Points", allow_zero=False)

    for name, field, limit_table in (
        ("Internal Cells", "Cell Index", "Cells Face and Orientation Info"),
        ("Internal Faces", "Face Index", "Faces FacePoint Indexes"),
        ("External Faces", "Face Index", "Faces FacePoint Indexes"),
    ):
        pairs = table(name)
        _check(pairs.ndim == 1 and pairs.dtype.names == ("Region ID", field),
               f"Land Cover {name}: invalid membership layout")
        ids, indices = pairs["Region ID"], pairs[field]
        _check(bool(np.all((ids >= 0) & (ids < len(attrs)))), f"Land Cover {name}: invalid Region ID")
        for rid in np.unique(ids):
            area = attrs[rid]["2D Area Name"].decode("utf-8")
            limit_path = f"Geometry/2D Flow Areas/{area}/{limit_table}"
            _check(bool(area) and limit_path in f, f"Land Cover {name}: unknown flow area {area!r}")
            selected = indices[ids == rid]
            bound = f[limit_path].shape[0]
            _check(bool(np.all((selected >= 0) & (selected < bound))),
                   f"Land Cover {name}: invalid {field} in region {rid}")

    return ["region names and calibration columns", "packed polygons and finite coordinates",
            "area-local cell and face indexes"]


def _attr_equal(a, want) -> bool:
    if want is None:
        return True
    v = np.asarray(a).ravel()
    if v.size != 1:
        return False
    v = v[0]
    if isinstance(want, bool) or (isinstance(want, int) and not isinstance(v, (float, np.floating))):
        return int(v) == int(want)
    return np.float32(v) == np.float32(want)


def _check_replacement(d: h5py.Dataset, a: np.ndarray) -> None:
    if d.dtype.newbyteorder("=") != a.dtype.newbyteorder("="):
        raise TypeError(f"{d.name}: dtype {a.dtype} != native {d.dtype}")
    if d.shape == a.shape:
        return
    if d.ndim != a.ndim or d.shape[1:] != a.shape[1:] or d.chunks is None:
        raise ValueError(f"{d.name}: shape {a.shape} incompatible with {d.shape}")
    if d.maxshape[0] is not None and d.maxshape[0] < a.shape[0]:
        raise ValueError(f"{d.name}: {a.shape[0]} rows exceed maxshape {d.maxshape}")


def _mixed_regions(bundle: Path, manifest: dict) -> dict[str, np.ndarray]:
    """Read the region products carried by the mixed bundle."""
    arrays = {}
    for entry in manifest.get("geometry_datasets") or []:
        path = entry["dataset"]
        group, _, name = path.rpartition("/")
        if group != REGION_GROUP:
            continue
        filename = entry["file"]
        _check(name in REGION_DATASETS and path not in arrays and Path(filename).name == filename,
               f"{path}: unexpected region bundle entry")
        dtype = entry["dtype"]
        if dtype.startswith("["):
            dtype = ast.literal_eval(dtype)
        arrays[path] = np.fromfile(bundle / filename, dtype=np.dtype(dtype)).reshape(entry["shape"])
    return arrays


def _scalar_text_attr(attrs, key: str) -> str | None:
    if key not in attrs:
        return None
    val = attrs[key]
    if isinstance(val, np.ndarray):
        if val.size != 1:
            return None
        val = val.reshape(()).item()
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="strict")
    if isinstance(val, str):
        return val
    return None


def _is_projected_us_survey_foot(wkt: str | None) -> bool:
    if not wkt:
        return False
    wkt = wkt.strip()
    if not (wkt.startswith("PROJCS[") and wkt.endswith("]")):
        return False
    body = wkt[len("PROJCS["):-1]
    quoted = False
    depth = 0
    start = 0
    scale = None
    for i, ch in enumerate(body + ","):
        if ch == '"':
            quoted = not quoted
        elif ch == "[" and not quoted:
            depth += 1
        elif ch == "]" and not quoted:
            depth -= 1
            if depth < 0:
                return False
        elif ch == "," and not quoted and depth == 0:
            field = body[start:i].strip()
            start = i + 1
            if "[" in field:
                key, value = field.split("[", 1)
                if key.rstrip() == "UNIT":
                    if not value.endswith("]") or "," not in value[:-1]:
                        return False
                    name, rest = value[:-1].split(",", 1)
                    if name.strip() != '"Foot_US"' or scale is not None:
                        return False
                    try:
                        number = float(rest.split(",", 1)[0].strip())
                    except ValueError:
                        return False
                    if not np.isfinite(number):
                        return False
                    scale = number
    if quoted or depth != 0 or scale is None:
        return False
    return abs(scale - (1200.0 / 3937.0)) <= 5.0e-11


def _verify_connectivity(
    f: h5py.File,
    conn: dict,
    expected: dict,
    raw_read,
    *,
    skip_value_check: set[str] | frozenset[str] = frozenset(),
) -> None:
    for path in conn["groups"]:
        _check(path in f and isinstance(f[path], h5py.Group), f"{path}: connectivity group is absent")
        datasets = set()
        f[path].visititems(lambda name, obj: datasets.add(f"{path}/{name}")
                           if isinstance(obj, h5py.Dataset) else None)
        _check(datasets == {name for name in expected if name.startswith(path + "/")},
               f"{path}: native and compiled connectivity inventories differ")
    for path, a in expected.items():
        _check(path in f and isinstance(f[path], h5py.Dataset), f"{path}: compiled dataset is absent")
        d = f[path]
        if path in skip_value_check:
            _check(d.shape == a.shape and d.dtype == a.dtype,
                   f"{path}: native shape or dtype differs from the generated table")
            continue
        _check(d.shape == a.shape and d.dtype == a.dtype and raw_read(d) == a.tobytes(),
               f"{path}: native connectivity differs from the generated table")
    for group, name, value in conn.get("attributes", []):
        actual = f[group].attrs.get(name)
        _check(actual is not None and int(actual) == value,
               f"{group}@{name}: native connectivity differs from the generated attribute")


def write_back(
    g_hdf: Path, bundle: Path, restore_mtime: bool = True, *, structure_bundle: Path | None = None
) -> dict:
    manifest, arrays = load_bundle(bundle)
    geom_arrays = load_geometry_datasets(bundle, manifest)
    geom_meta = _geometry_dataset_meta(manifest)
    mixed = bool(manifest["areas"] and manifest.get("one_d"))
    one_d = manifest.get("one_d") if mixed else None
    embedded_structures = manifest.get("structure_bundle")
    if embedded_structures is not None:
        _check(isinstance(embedded_structures, str) and Path(embedded_structures).name == embedded_structures
               and embedded_structures not in (".", ".."), "invalid structure bundle directory")
        embedded_path = (bundle / embedded_structures).resolve(strict=True)
        _check(embedded_path.parent == bundle.resolve(), "structure bundle must be inside the mixed bundle")
        _check(structure_bundle is None or structure_bundle.resolve() == embedded_path,
               "external structure bundle differs from the mixed manifest")
        structure_bundle = embedded_path
    _check(structure_bundle is None or mixed, "a structure bundle requires a mixed 1D/2D bundle")
    xs_arrays = {}
    verified_tables = {}
    xs_bridges = []
    culvert_structures = {}
    c_manifest = {}
    if one_d:
        if __package__:
            from .xs_tables import write_back as xs
            from .structures_2d import write_back as structures
        else:
            from xs_tables import write_back as xs
            from structures_2d import write_back as structures

        _check(not manifest.get("unqualified_components_allowed"),
               "combined write-back requires a bundle produced without component overrides")
        name = one_d.get("bundle")
        _check(isinstance(name, str) and Path(name).name == name and name not in (".", ".."),
               "invalid 1D bundle directory")
        source = Path(manifest["geometry_hdf"]).resolve(strict=True)
        xs_bundle = (bundle / name).resolve(strict=True)
        _check(xs_bundle.parent == bundle.resolve(), "1D bundle must be inside the enclosing bundle")
        xs_manifest, xs_arrays = xs.load_bundle(xs_bundle)
        _check(Path(xs_manifest["geometry_hdf"]).resolve(strict=True) == source,
               "the nested 1D bundle identifies a different source geometry")
        conn, verified_tables = xs.load_connectivity(xs_bundle, xs_manifest)
        xs_bridges = xs.load_bridges(xs_bundle, xs_manifest, verified_tables)
        for bspec, _, _ in xs_bridges:
            xs.check_bridge_plan(bspec)
        region_tables = _mixed_regions(bundle, manifest) if mixed else {}
        _check(bool(verified_tables), "combined write-back requires compiled 1D connectivity")
        if mixed:
            groups = {f"{xs.GEOM_PREPROCESS}/{g}" for g in xs.RETAINED_GROUPS}
            _check(groups <= set(conn["groups"]), "the mixed bundle lacks required 1D connectivity groups")
        for path in geom_arrays.keys() & xs_arrays.keys():
            a, b = geom_arrays[path], xs_arrays[path]
            _check(a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes(),
                   f"{path}: conflicting products in the enclosing and nested bundles")
        for path in geom_arrays.keys() & verified_tables.keys():
            a, b = geom_arrays[path], verified_tables[path]
            _check(a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes(),
                   f"{path}: conflicting products in the enclosing and nested connectivity bundles")
        if structure_bundle is not None:
            weir_source, group, structure_arrays = structures.read_bundle(structure_bundle, False)
            _check(group == structures.GROUP,
                   f"mixed write-back requires a structure bundle for {structures.GROUP}")
            _check(weir_source.resolve(strict=True) == source,
                   "the structure bundle must identify the same source geometry")
            _check(set(structure_arrays) == {"Default Weir Connectivity"},
                   "mixed write-back requires only the compiled default weir table")
            verified_tables[WEIR_CONNECTIVITY] = structure_arrays["Default Weir Connectivity"]
        if manifest.get("culverts"):
            if __package__:
                from .xs_tables import structure_write_back as struct_wb
            else:
                from xs_tables import structure_write_back as struct_wb
            culvert_bundle = (bundle / "culverts").resolve(strict=True)
            _check(culvert_bundle.parent == bundle.resolve(), "culvert bundle must be inside the mixed bundle")
            c_manifest, culvert_structures = struct_wb.load_bundle(culvert_bundle)
            _check(Path(c_manifest["geometry_hdf"]).resolve(strict=True) == source,
                   "culvert bundle identifies a different source geometry")
    with _writeback_lock(g_hdf):
        st = g_hdf.stat()
        rec: dict = {"geometry_hdf": str(g_hdf), "bundle": str(bundle), "mode": manifest.get("mode"), "areas": {}}
        corrections = [c["id"] for c in manifest.get("corrections") or []]
        rec["corrections"] = corrections
        by_area: dict[str, dict[str, np.ndarray]] = {}
        for (area, ds), a in arrays.items():
            by_area.setdefault(area, {})[ds] = a
        with h5py.File(g_hdf, "r") as f:
            fv = f.attrs["File Version"]
            fv = fv.decode() if isinstance(fv, bytes) else str(fv)
            has_storage_associations = validate_storage_associations(geom_arrays, f, g_hdf, manifest)
            if has_storage_associations:
                units = _scalar_text_attr(f.attrs, "Units System") or ""
                _check(units.strip().lower() == "us customary",
                       "storage-area association write-back requires US Customary geometry")
                proj = _scalar_text_attr(f.attrs, "Projection")
                _check(_is_projected_us_survey_foot(proj),
                       "storage-area association write-back requires a projected US survey foot CRS (LOCAL_CS is comparison-only)")
                info = f[f"{STORAGE_GROUP}/Polygon Info"][()]
                _check(info.ndim == 2 and info.shape[1] == 4 and bool(np.all(info[:, 3] <= 1)),
                       "multipart storage-area polygons require native preprocessing")
            # A completed Mapper 7.x replay can retain the original 6.5 root label. Admit
            # the existing layout only when the bundle supplies verified association inputs.
            legacy_storage_layout = (
                fv == "HEC-RAS 6.5 February 2024" and has_storage_associations and not one_d
                and f.attrs.get("Units System") in (b"US Customary", "US Customary")
            )
            if fv == LEGACY_66:
                _check(manifest.get("file_version") == fv and bool(by_area),
                       "HEC-RAS 6.6 requires a matching 2D bundle")
                _check(not (manifest.get("one_d") or manifest.get("pipe_bundle")
                            or manifest.get("unqualified_components_allowed") or has_storage_associations),
                       "HEC-RAS 6.6 write-back only supports qualified 2D products")
                # A 7.x Mapper recompute can retain an older root label. Never leave
                # stale profiles in a file that actually uses the newer layout.
                for area in by_area:
                    group = f[f"Geometry/2D Flow Areas/{area}"]
                    _check(not any(name in group for name in (
                        "Faces Profile Info", "Faces Profile Values", "FacePoints Elevation"
                    )), f"{area}: HEC-RAS 6.6 write-back requires the native 6.6 layout")
            if fv not in SUPPORTED_FILE_VERSIONS and not legacy_storage_layout:
                raise ValueError(f"root File Version {fv!r} not in {sorted(SUPPORTED_FILE_VERSIONS)!r}")
            if "file_version" in manifest and manifest["file_version"] != fv:
                raise ValueError(
                    f"bundle file_version {manifest['file_version']!r} does not match target File Version {fv!r}"
                )
            cg = f["Geometry"].attrs.get("Complete Geometry", b"")
            if (cg.decode() if isinstance(cg, bytes) else str(cg)).lower() != "true":
                raise ValueError("Complete Geometry is not True")
            if one_d:
                checks = xs.check_target(f, xs_manifest, source, verified_tables, retain_connectivity=True)
                checks.extend(xs.validate(xs_manifest, xs_arrays, f))
                structure_attrs = f.get("Geometry/Structures/Attributes")
                if mixed and structure_attrs is not None and any(
                    t.strip() == b"Lateral" for t in structure_attrs["Type"]
                ):
                    _check(WEIR_CONNECTIVITY in verified_tables,
                           "mixed lateral structures require the compiled default weir table")
                region_attributes = f.get(f"{REGION_GROUP}/Attributes")
                if mixed and region_attributes is not None and region_attributes.size:
                    _check(len(region_tables) == len(REGION_DATASETS),
                           "mixed write-back requires the full land-cover region bundle")
                writable_verified = geom_arrays.keys() & verified_tables.keys()
                _verify_connectivity(
                    f,
                    conn,
                    verified_tables | region_tables,
                    xs.raw_read,
                    skip_value_check=writable_verified,
                )
                for path, a in xs_arrays.items():
                    _check(path in f, f"{path}: the writer never creates datasets")
                    _check_replacement(f[path], a)
                for bspec, binfo, bvalues in xs_bridges:
                    bgroup = f"{xs.STRUCTURE_TABLES}/{bspec['structure']}"
                    for leaf, arr in (("Info", binfo), ("Values", bvalues)):
                        bpath = f"{bgroup}/{leaf}"
                        _check(bpath in f, f"{bpath}: the writer never creates bridge datasets")
                        _check_replacement(f[bpath], arr)
                if culvert_structures:
                    struct_wb.check_target(f, culvert_structures, source)
                rec["one_d"] = {
                    "validation": checks,
                    "datasets": sorted(xs_arrays),
                    "bridge_structures": [bspec["structure"] for bspec, _, _ in xs_bridges],
                    "culvert_structures": sorted(culvert_structures),
                    "connectivity_verified": sorted(verified_tables),
                    "region_datasets_verified": sorted(region_tables),
                }
            for am in manifest["areas"]:
                area = am["area"]
                g = f[f"Geometry/2D Flow Areas/{area}"]
                bad = [k for k, v in am["attributes"].items() if k not in g.attrs or not _attr_equal(g.attrs[k], v)]
                if bad:
                    raise ValueError(f"{area}: engine attributes differ from the file: {bad}")
                t = by_area.get(area, {})
                for ds, a in t.items():
                    if ds not in g:
                        raise ValueError(f"{area}/{ds} does not exist; the writer never creates datasets")
                    _check_replacement(g[ds], a)
                ar = {"validation": validate_area(area, t, g),
                      "written_equals_existing": {ds: bool(g[ds].shape == a.shape and g[ds][()].tobytes() == a.astype(g[ds].dtype).tobytes())
                                                  for ds, a in t.items()},
                      "attributes_verified": sorted(am["attributes"])}
                rec["areas"][area] = ar
            if geom_arrays:
                geom_eq = {}
                geom_inputs_verified = {}
                for path, a in geom_arrays.items():
                    if path not in f:
                        raise ValueError(f"{path} does not exist; the writer never creates datasets")
                    d = f[path]
                    if not _dtype_compatible(a.dtype, d.dtype):
                        raise TypeError(f"{path}: dtype {a.dtype} != native {d.dtype}")
                    if d.shape != a.shape:
                        if path not in LAND_COVER_DATASETS:
                            raise ValueError(f"{path}: shape {a.shape} != native {d.shape}")
                        if d.ndim != a.ndim or d.shape[1:] != a.shape[1:]:
                            raise ValueError(f"{path}: shape {a.shape} incompatible with {d.shape}")
                        if d.maxshape[0] is not None and d.maxshape[0] < a.shape[0]:
                            raise ValueError(f"{path}: {a.shape[0]} rows exceed maxshape {d.maxshape}")
                    if path == STORAGE_POLYGON_AREA:
                        _check(bool(np.all(np.isfinite(a) & (a >= 0))), f"{path}: values must be finite and non-negative")
                    if path == STORAGE_POLYGON_AREA or path in STORAGE_ASSOCIATION_DATASETS:
                        want_sha = geom_meta.get(path, {}).get("source_inputs_sha256")
                        if not want_sha:
                            raise ValueError(
                                f"{path}: manifest entry is missing source_inputs_sha256; refusing unverified write"
                            )
                        got_sha = storage_polygon_inputs_sha256(f)
                        if got_sha != want_sha:
                            raise ValueError(
                                f"{path}: target polygon inputs sha256 {got_sha} != bundle source {want_sha}; "
                                "refusing to write stale storage-area tables"
                            )
                        geom_inputs_verified[path] = True
                    geom_eq[path] = bool(d.shape == a.shape and d[()].tobytes() == a.astype(d.dtype).tobytes())
                lc_validation = validate_land_cover_regions(geom_arrays, f)
                rec["geometry_datasets"] = {
                    "written_equals_existing": geom_eq,
                    "source_inputs_sha256_verified": geom_inputs_verified,
                    "land_cover_validation": lc_validation,
                }
        rec["sha256_before"] = sha256(g_hdf)
        before = dataset_hashes(g_hdf)
        token = f"{os.getpid()}.{uuid.uuid4().hex[:8]}"
        backup = g_hdf.with_name(f"{g_hdf.name}.pre-writeback.{token}.bak")
        staged = g_hdf.with_name(f".{g_hdf.name}.writeback-stage.{token}.tmp")
        shutil.copy2(g_hdf, backup)
        rec["backup"] = str(backup)
        try:
            shutil.copy2(g_hdf, staged)
            with h5py.File(staged, "r+") as f:
                if one_d:
                    xs.check_source_inputs(f, xs_manifest, "staged target")
                for area, t in by_area.items():
                    g = f[f"Geometry/2D Flow Areas/{area}"]
                    for ds, a in t.items():
                        d = g[ds]
                        if d.shape != a.shape:
                            d.resize(a.shape)
                        d[...] = a.astype(d.dtype)
                for path, a in geom_arrays.items():
                    d = f[path]
                    if d.shape != a.shape:
                        d.resize(a.shape)
                    buf = np.ascontiguousarray(a.astype(d.dtype))
                    if d.dtype.names is not None:
                        # Write with the dataset's exact HDF5 compound type so H5T_STR_NULLTERM
                        # fixed-width strings written without trailing NULs are not truncated.
                        d.id.write(h5py.h5s.ALL, h5py.h5s.ALL, buf, mtype=d.id.get_type())
                    else:
                        d[...] = buf
                for path, a in xs_arrays.items():
                    if path in geom_arrays:
                        continue
                    d = f[path]
                    if d.shape != a.shape:
                        d.resize(a.shape)
                    d[...] = a.astype(d.dtype)
                bridge_written = {}
                if xs_bridges:
                    bridge_written = xs.write_bridges(f, xs_manifest, xs_bridges)
                culvert_written = {}
                if culvert_structures:
                    struct_wb.write(f, c_manifest, culvert_structures)
                    for cname, (cinfo, cvalues, _) in culvert_structures.items():
                        culvert_written[f"{xs.STRUCTURE_TABLES}/{cname}/Info"] = cinfo
                        culvert_written[f"{xs.STRUCTURE_TABLES}/{cname}/Values"] = cvalues
                if (
                    one_d
                    and xs_manifest.get("inline_count", 0)
                    and not xs_bridges
                    and not culvert_structures
                    and not xs.storage_rating_entries(xs_manifest)
                ):
                    families = f.require_group(xs.STRUCTURE_TABLES)
                    families.attrs["NRCF"] = np.int32(0)
                if WEIR_CONNECTIVITY in verified_tables:
                    d = f[WEIR_CONNECTIVITY]
                    d.id.write(h5py.h5s.ALL, h5py.h5s.ALL, verified_tables[WEIR_CONNECTIVITY],
                               mtype=d.id.get_type())
                if corrections:
                    f.attrs[CORRECTIONS_ATTRIBUTE] = np.bytes_(";".join(corrections))
            with h5py.File(staged, "r") as f:
                for area, t in by_area.items():
                    g = f[f"Geometry/2D Flow Areas/{area}"]
                    for ds, a in t.items():
                        if g[ds][()].tobytes() != a.astype(g[ds].dtype).tobytes():
                            raise RuntimeError(f"{area}/{ds} failed exact readback")
                for path, a in geom_arrays.items():
                    d = f[path]
                    if d[()].tobytes() != a.astype(d.dtype).tobytes():
                        raise RuntimeError(f"{path} failed exact readback")
                if one_d:
                    _verify_connectivity(f, conn, verified_tables | region_tables, xs.raw_read)
                for path, a in xs_arrays.items():
                    d = f[path]
                    if d.shape != a.shape or d[()].tobytes() != a.astype(d.dtype).tobytes():
                        raise RuntimeError(f"{path} failed exact readback")
                for path, a in (bridge_written | culvert_written).items():
                    d = f[path]
                    if d.shape != a.shape or d[()].tobytes() != a.astype(d.dtype).tobytes():
                        raise RuntimeError(f"{path} failed exact readback")
            after = dataset_hashes(staged)
            written = (
                {f"Geometry/2D Flow Areas/{a}/{ds}" for a, t in by_area.items() for ds in t}
                | set(geom_arrays) | set(xs_arrays)
                | set(bridge_written) | set(culvert_written)
            )
            if WEIR_CONNECTIVITY in verified_tables:
                written.add(WEIR_CONNECTIVITY)
            rec["datasets_tracked"] = len(before)
            rec["datasets_written"] = len(written)
            rec["datasets_changed"] = sorted(k for k in before.keys() | after.keys() if before.get(k) != after.get(k))
            rec["untouched_datasets_changed"] = sorted(k for k in rec["datasets_changed"] if k not in written)
            rec["sha256_after"] = sha256(staged)
            rec["file_byte_identical"] = rec["sha256_after"] == rec["sha256_before"]
            rec["mtime_restored"] = restore_mtime
            if rec["untouched_datasets_changed"]:
                with h5py.File(staged, "r") as f:
                    written_ids = {h5py.h5o.get_info(f[name].id).addr for name in written}
                    aliases = [name for name in rec["untouched_datasets_changed"]
                               if name in f and isinstance(f[name], h5py.Dataset)
                               and h5py.h5o.get_info(f[name].id).addr in written_ids]
                if aliases:
                    rec["written_aliases"] = aliases
                    rec["untouched_datasets_changed"] = sorted(
                        set(rec["untouched_datasets_changed"]) - set(aliases)
                    )
                if rec["untouched_datasets_changed"]:
                    raise RuntimeError(
                        f"datasets outside the bundle changed: {rec['untouched_datasets_changed'][:5]}"
                    )
            if one_d or has_storage_associations:
                _check(sha256(g_hdf) == rec["sha256_before"], "target changed during write-back")
            if restore_mtime:
                os.utime(staged, ns=(st.st_atime_ns, st.st_mtime_ns))
            os.replace(staged, g_hdf)
        except Exception:
            staged.unlink(missing_ok=True)
            raise
        return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("geometry_hdf", type=Path)
    ap.add_argument("bundle", type=Path)
    ap.add_argument("--receipt", type=Path)
    ap.add_argument("--keep-mtime", action="store_true", help="keep the new write mtime")
    ap.add_argument("--structure-bundle", type=Path, help="verified lateral weir connectivity for mixed write-back")
    args = ap.parse_args()
    rec = write_back(args.geometry_hdf, args.bundle, restore_mtime=not args.keep_mtime,
                     structure_bundle=args.structure_bundle)
    text = json.dumps(rec, indent=2)
    if args.receipt:
        args.receipt.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
