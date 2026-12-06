"""Reproduce the public Chippewa_2D terrain-modifications CI fixture.

Authors twelve face-crossing terrain-modification layers onto a copy of the public HEC-RAS
``Chippewa_2D`` example project using RAS Commander's ``RasTerrainModWriter`` (for polygon
with boundary-from-terrain + interior control points, high-ground levee, fill-surface levee,
and channel) plus RAS Mapper's chunked/gzip ``/Modifications`` layout (for constant polygons,
shape-file-Z polygons, multi-part polygons, circles/ellipses including a rotated non-circular
ellipse exercising native defect W-1, rectangles, triangles, piers, and trees).

Usage::

    python scripts/build_chippewa_terrain_mods_fixture.py <output_dir> [--source-zip <Example_Projects_7_0.zip>]

To regenerate the native oracle ``Chippewa_2D.g01.hdf`` on a Windows host with HEC-RAS 7.0.2
(and optionally 7.0.1) installed, pass ``--run-native`` (runs via ``RasCmdr.compute_plan`` on
local disk with single-worker managed thread pool).
"""
from __future__ import annotations

import argparse
import os
import pathlib
import shutil
import zipfile

import h5py
import numpy as np


def _create_chunked(g: h5py.Group, name: str, data) -> h5py.Dataset:
    arr = np.asarray(data)
    if arr.size == 0:
        chunks = (1,) + arr.shape[1:] if arr.ndim > 1 else (1,)
        return g.create_dataset(name, data=arr, maxshape=(None,) + arr.shape[1:], chunks=chunks)
    return g.create_dataset(name, data=arr, chunks=True, compression="gzip")


def _col_attrs(ds: h5py.Dataset, cols: list[str], row: str, ftype: str | None = None) -> None:
    ds.attrs["Column"] = np.array([c.encode("ascii") for c in cols])
    ds.attrs["Row"] = np.bytes_(row)
    if ftype:
        ds.attrs["Feature Type"] = np.bytes_(ftype)


def _add_const_polygon_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    feats = [
        {
            "ring": [
                [1025320.0, 7851860.0],
                [1025780.0, 7851880.0],
                [1025760.0, 7852260.0],
                [1025300.0, 7852240.0],
            ],
            "value": 684.5,
            "et": "SetValue",
        },
        {
            "ring": [
                [1025920.0, 7851850.0],
                [1026360.0, 7851860.0],
                [1026340.0, 7852240.0],
                [1026130.0, 7852060.0],
                [1025910.0, 7852230.0],
            ],
            "value": 668.0,
            "et": "SetIfLower",
        },
        {
            "ring": [
                [1025550.0, 7852120.0],
                [1026020.0, 7852120.0],
                [1026020.0, 7852420.0],
                [1025550.0, 7852420.0],
            ],
            "value": 2.25,
            "et": "Add",
        },
    ]
    with h5py.File(terrain_hdf, "a") as f:
        root = f.require_group("Modifications")
        g = root.create_group(name)
        g.attrs["Type"] = np.bytes_("Polygon")
        g.attrs["Priority"] = np.int32(priority)
        at = np.zeros(
            len(feats),
            dtype=[
                ("Name", "S16"),
                ("Elevation Value", "<f4"),
                ("Elevation Type", "S11"),
                ("Elev Pt Tolerance", "<f4"),
                ("Generate Boundary Elevations", "u1"),
                ("Use ShapeFile Z Elevations", "u1"),
            ],
        )
        info, parts, pts, pinfo = [], [], [], []
        for k, feat in enumerate(feats):
            ring = [list(map(float, p)) for p in feat["ring"]]
            if ring[0] != ring[-1]:
                ring.append(ring[0])
            at[k] = (f"PolyConst {k + 1}".encode(), feat["value"], feat["et"].encode(), 20.0, 0, 0)
            info.append([len(pts), len(ring), len(parts), 1])
            parts.append([0, len(ring)])
            pts.extend(ring)
            pinfo.append([0, 0])
        _create_chunked(g, "Attributes", at)
        _col_attrs(
            _create_chunked(g, "Polygon Info", np.array(info, "<i4")),
            ["Point Starting Index", "Point Count", "Part Starting Index", "Part Count"],
            "Feature",
            "Polygon",
        )
        _col_attrs(
            _create_chunked(g, "Polygon Parts", np.array(parts, "<i4")),
            ["Point Starting Index", "Point Count"],
            "Part",
        )
        _col_attrs(_create_chunked(g, "Polygon Points", np.array(pts, "<f8")), ["X", "Y"], "Points")
        _col_attrs(_create_chunked(g, "Profile Info", np.array(pinfo, "<i4")), ["Starting Index", "Count"], "Feature")
        _col_attrs(_create_chunked(g, "Profile Values", np.zeros((0, 2), "<f4")), ["X", "Y"], "Values")
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="PolygonElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _add_ellipse_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    feats = [
        {"x": 1025980.0, "y": 7855820.0, "rx": 185.0, "ry": 185.0, "angle": 0.0, "value": 689.5, "et": "SetIfHigher"},
        {"x": 1026600.0, "y": 7855860.0, "rx": 220.0, "ry": 105.0, "angle": 0.0, "value": 668.5, "et": "SetIfLower"},
        {"x": 1026360.0, "y": 7856720.0, "rx": 240.0, "ry": 95.0, "angle": 32.5, "value": 686.5, "et": "SetValue"},
        {"x": 1026120.0, "y": 7855950.0, "rx": 130.0, "ry": 130.0, "angle": 0.0, "value": 1.75, "et": "Add"},
    ]
    with h5py.File(terrain_hdf, "a") as f:
        root = f.require_group("Modifications")
        g = root.create_group(name)
        g.attrs["Type"] = np.bytes_("Circle")
        g.attrs["Priority"] = np.int32(priority)
        at = np.zeros(len(feats), dtype=[("Name", "S16"), ("Elevation Value", "<f4"), ("Elevation Type", "S11")])
        rows = []
        for k, feat in enumerate(feats):
            at[k] = (f"Ellipse {k + 1}".encode(), feat["value"], feat["et"].encode())
            rows.append([feat["x"], feat["y"], feat["rx"], feat["ry"], feat["angle"]])
        _create_chunked(g, "Attributes", at)
        d = _create_chunked(g, "Circles", np.array(rows, "<f8"))
        d.attrs["Column Ordering"] = np.bytes_("X, Y, RadiusX, RadiusY, AngleRotation")
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="EllipseElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _add_shapez_polygon_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    feats = [
        {
            "name": "ShapeZ_Higher_CP",
            "ring": [
                [1025080.0, 7851430.0, 686.0],
                [1025560.0, 7851440.0, 690.0],
                [1025550.0, 7851760.0, 691.5],
                [1025090.0, 7851750.0, 687.5],
            ],
            "value": 680.0,
            "et": "SetIfHigher",
        },
        {
            "name": "ShapeZ_Lower",
            "ring": [
                [1025700.0, 7851440.0, 667.0],
                [1026140.0, 7851450.0, 669.5],
                [1026130.0, 7851760.0, 670.5],
                [1025710.0, 7851750.0, 668.0],
            ],
            "value": 668.0,
            "et": "SetIfLower",
        },
        {
            "name": "ShapeZ_Add",
            "ring": [
                [1026200.0, 7851460.0, 1.5],
                [1026540.0, 7851470.0, 2.5],
                [1026530.0, 7851740.0, 3.25],
                [1026210.0, 7851730.0, 2.0],
            ],
            "value": 0.0,
            "et": "Add",
        },
    ]
    control_pts = [
        (1025320.0, 7851595.0, 693.0),
    ]
    with h5py.File(terrain_hdf, "a") as f:
        root = f.require_group("Modifications")
        g = root.create_group(name)
        g.attrs["Type"] = np.bytes_("Polygon")
        g.attrs["Priority"] = np.int32(priority)
        at = np.zeros(
            len(feats),
            dtype=[
                ("Name", "S20"),
                ("Elevation Value", "<f4"),
                ("Elevation Type", "S11"),
                ("Elev Pt Tolerance", "<f4"),
                ("Generate Boundary Elevations", "u1"),
                ("Use ShapeFile Z Elevations", "u1"),
            ],
        )
        info, parts, pts, pinfo = [], [], [], []
        for k, feat in enumerate(feats):
            ring = [list(map(float, p)) for p in feat["ring"]]
            if ring[0] != ring[-1]:
                ring.append(ring[0])
            at[k] = (feat["name"].encode(), feat["value"], feat["et"].encode(), 20.0, 0, 1)
            info.append([len(pts), len(ring), len(parts), 1])
            parts.append([0, len(ring)])
            pts.extend(ring)
            pinfo.append([0, 0])
        _create_chunked(g, "Attributes", at)
        _col_attrs(
            _create_chunked(g, "Polygon Info", np.array(info, "<i4")),
            ["Point Starting Index", "Point Count", "Part Starting Index", "Part Count"],
            "Feature",
            "Polygon",
        )
        _col_attrs(
            _create_chunked(g, "Polygon Parts", np.array(parts, "<i4")),
            ["Point Starting Index", "Point Count"],
            "Part",
        )
        _col_attrs(_create_chunked(g, "Polygon Points", np.array(pts, "<f8")), ["X", "Y", "Z"], "Points")
        _col_attrs(_create_chunked(g, "Profile Info", np.array(pinfo, "<i4")), ["Starting Index", "Count"], "Feature")
        _col_attrs(_create_chunked(g, "Profile Values", np.zeros((0, 2), "<f4")), ["X", "Y"], "Values")
        cp = g.create_group("Control Points")
        cp_at = np.zeros(len(control_pts), dtype=[("Name", "S16"), ("Elevation", "<f4")])
        cp_pts = []
        for i, (cx, cy, cz) in enumerate(control_pts):
            cp_at[i] = (f"CP {i + 1}".encode(), cz)
            cp_pts.append([cx, cy])
        _create_chunked(cp, "Attributes", cp_at)
        _col_attrs(_create_chunked(cp, "Points", np.array(cp_pts, "<f8")), ["X", "Y"], "Points")
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="PolygonElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _add_multipart_polygon_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    feats = [
        {
            "name": "MP_Islands",
            "rings": [
                [
                    [1025020.0, 7853200.0],
                    [1025340.0, 7853200.0],
                    [1025340.0, 7853540.0],
                    [1025020.0, 7853540.0],
                ],
                [
                    [1025500.0, 7853220.0],
                    [1025820.0, 7853220.0],
                    [1025820.0, 7853560.0],
                    [1025500.0, 7853560.0],
                ],
            ],
            "value": 685.5,
            "et": "SetValue",
        },
        {
            "name": "MP_OuterHole",
            "rings": [
                [
                    [1026040.0, 7853190.0],
                    [1026780.0, 7853190.0],
                    [1026780.0, 7853600.0],
                    [1026040.0, 7853600.0],
                ],
                [
                    [1026240.0, 7853300.0],
                    [1026240.0, 7853490.0],
                    [1026580.0, 7853490.0],
                    [1026580.0, 7853300.0],
                ],
            ],
            "value": 688.0,
            "et": "SetIfHigher",
        },
    ]
    with h5py.File(terrain_hdf, "a") as f:
        root = f.require_group("Modifications")
        g = root.create_group(name)
        g.attrs["Type"] = np.bytes_("Polygon")
        g.attrs["Priority"] = np.int32(priority)
        at = np.zeros(
            len(feats),
            dtype=[
                ("Name", "S16"),
                ("Elevation Value", "<f4"),
                ("Elevation Type", "S11"),
                ("Elev Pt Tolerance", "<f4"),
                ("Generate Boundary Elevations", "u1"),
                ("Use ShapeFile Z Elevations", "u1"),
            ],
        )
        info, parts, pts, pinfo = [], [], [], []
        for k, feat in enumerate(feats):
            pt_start = len(pts)
            part_start = len(parts)
            rel_offset = 0
            for raw_ring in feat["rings"]:
                ring = [list(map(float, p)) for p in raw_ring]
                if ring[0] != ring[-1]:
                    ring.append(ring[0])
                parts.append([rel_offset, len(ring)])
                rel_offset += len(ring)
                pts.extend(ring)
            at[k] = (feat["name"].encode(), feat["value"], feat["et"].encode(), 20.0, 0, 0)
            info.append([pt_start, rel_offset, part_start, len(feat["rings"])])
            pinfo.append([0, 0])
        _create_chunked(g, "Attributes", at)
        _col_attrs(
            _create_chunked(g, "Polygon Info", np.array(info, "<i4")),
            ["Point Starting Index", "Point Count", "Part Starting Index", "Part Count"],
            "Feature",
            "Polygon",
        )
        _col_attrs(
            _create_chunked(g, "Polygon Parts", np.array(parts, "<i4")),
            ["Point Starting Index", "Point Count"],
            "Part",
        )
        _col_attrs(_create_chunked(g, "Polygon Points", np.array(pts, "<f8")), ["X", "Y"], "Points")
        _col_attrs(_create_chunked(g, "Profile Info", np.array(pinfo, "<i4")), ["Starting Index", "Count"], "Feature")
        _col_attrs(_create_chunked(g, "Profile Values", np.zeros((0, 2), "<f4")), ["X", "Y"], "Values")
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="PolygonElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _affine_attrs(rows: list[tuple[str, float, str]]) -> np.ndarray:
    at = np.zeros(
        len(rows),
        dtype=[("Name", "S24"), ("Elevation Value", "<f4"), ("Elevation Type", "S11")],
    )
    for k, (nm, ev, et) in enumerate(rows):
        at[k] = (nm.encode(), ev, et.encode())
    return at


def _add_rectangle_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    rows = [
        [1025320.0, 7854360.0, 220.0, 130.0, 0.0],
        [1025880.0, 7854380.0, 260.0, 110.0, 27.5],
        [1026440.0, 7854370.0, 240.0, 120.0, -38.0],
        [1026920.0, 7854360.0, 190.0, 100.0, 15.0],
    ]
    at = _affine_attrs(
        [
            ("Rect 1", 686.0, "SetValue"),
            ("Rect 2", 689.0, "SetIfHigher"),
            ("Rect 3", 667.5, "SetIfLower"),
            ("Rect 4", 2.0, "Add"),
        ]
    )
    with h5py.File(terrain_hdf, "a") as f:
        g = f.require_group("Modifications").create_group(name)
        g.attrs["Type"] = np.bytes_("Rectangle")
        g.attrs["Priority"] = np.int32(priority)
        _create_chunked(g, "Attributes", at)
        _create_chunked(g, "Rectangles", np.array(rows, "<f8"))
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="RectangleElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _add_triangle_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    rows = [
        [1025600.0, 7855320.0, 1025490.0, 7855230.0, 1025720.0, 7855230.0, 1025600.0, 7855420.0, 0.0],
        [1026140.0, 7855320.0, 1026020.0, 7855220.0, 1026270.0, 7855240.0, 1026120.0, 7855430.0, 33.0],
        [1026680.0, 7855320.0, 1026560.0, 7855230.0, 1026800.0, 7855240.0, 1026660.0, 7855420.0, -48.0],
        [1027120.0, 7855320.0, 1027030.0, 7855240.0, 1027220.0, 7855240.0, 1027120.0, 7855410.0, 17.5],
    ]
    at = _affine_attrs(
        [
            ("Tri 1", 685.0, "SetValue"),
            ("Tri 2", 688.5, "SetIfHigher"),
            ("Tri 3", 668.0, "SetIfLower"),
            ("Tri 4", 1.75, "Add"),
        ]
    )
    with h5py.File(terrain_hdf, "a") as f:
        g = f.require_group("Modifications").create_group(name)
        g.attrs["Type"] = np.bytes_("Triangle")
        g.attrs["Priority"] = np.int32(priority)
        _create_chunked(g, "Attributes", at)
        _create_chunked(g, "Triangles", np.array(rows, "<f8"))
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="TriangleElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _add_pier_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    rows = [
        # Dual ellipse caps rotated 135 deg (exercises native dual-ellipse raster rotation reuse)
        [1026240.0, 7857300.0, 130.0, 190.0, 0.0, 0.0, 65.0, 80.0, 0.0, 0.0, 0.0, 65.0, 70.0, 0.0, 135.0],
        # Dual triangle caps rotated -28 deg
        [1026620.0, 7857300.0, 120.0, 170.0, 0.0, 0.0, 60.0, 85.0, 1.0, 0.0, 0.0, 60.0, 75.0, 1.0, -28.0],
        # Mixed ellipse top + triangle bottom rotated 42 deg
        [1026980.0, 7857300.0, 110.0, 160.0, 0.0, 0.0, 55.0, 70.0, 0.0, 0.0, 0.0, 55.0, 70.0, 1.0, 42.0],
        # Cap-only dual ellipse rotated 20 deg
        [0.0, 0.0, 0.0, 0.0, 1027140.0, 7857160.0, 50.0, 55.0, 0.0, 1027140.0, 7857160.0, 50.0, 55.0, 0.0, 20.0],
    ]
    at = _affine_attrs(
        [
            ("Pier EE 135", 687.5, "SetValue"),
            ("Pier TT", 689.5, "SetIfHigher"),
            ("Pier ET", 668.5, "SetIfLower"),
            ("Pier CapsOnly", 2.5, "Add"),
        ]
    )
    with h5py.File(terrain_hdf, "a") as f:
        g = f.require_group("Modifications").create_group(name)
        g.attrs["Type"] = np.bytes_("Pier")
        g.attrs["Priority"] = np.int32(priority)
        _create_chunked(g, "Attributes", at)
        _create_chunked(g, "Piers", np.array(rows, "<f8"))
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="PierElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _add_tree_layer(
    terrain_hdf: pathlib.Path, rasmap: pathlib.Path, name: str, priority: int
) -> None:
    from ras_commander.terrain import RasTerrainModWriter

    rows = [
        # Rectangular trunk rotated 35 deg, SetIfHigher (eff trunk = 652 + 36 = 688)
        [1026260.0, 7857840.0, 36.0, 190.0, 0.0, 70.0, 140.0, 35.0],
        # Sharp trunk rotated -42 deg, SetValue (eff trunk = 651.5 + 34 = 685.5)
        [1026640.0, 7857860.0, 34.0, 200.0, 1.0, 75.0, 150.0, -42.0],
        # Rectangular trunk rotated 18 deg, Add (exercises native Add zeroing + multi-face RootWad)
        [1026980.0, 7857860.0, 14.0, 180.0, 0.0, 80.0, 150.0, 18.0],
    ]
    at = _affine_attrs(
        [
            ("Tree Rect High", 652.0, "SetIfHigher"),
            ("Tree Sharp Set", 651.5, "SetValue"),
            ("Tree Rect Add", 2.0, "Add"),
        ]
    )
    with h5py.File(terrain_hdf, "a") as f:
        g = f.require_group("Modifications").create_group(name)
        g.attrs["Type"] = np.bytes_("Tree")
        g.attrs["Priority"] = np.int32(priority)
        _create_chunked(g, "Attributes", at)
        _create_chunked(g, "Trees", np.array(rows, "<f8"))
    RasTerrainModWriter._update_rasmap_xml(
        rasmap,
        terrain_hdf,
        name,
        mod_type="TreeElevationModificationLayer",
        default_mod_type=0,
        elev_pt_tolerance=20.0,
        group_name="Modifications",
    )


def _safe_extract_target(out_root: pathlib.Path, rel_posix: str) -> pathlib.Path:
    """Resolve a zip member path strictly inside ``out_root`` (reject traversal/absolute/drive paths)."""
    if not rel_posix or rel_posix.startswith(("/", "\\")):
        raise ValueError(f"Unsafe absolute archive member path: {rel_posix!r}")
    norm = rel_posix.replace("\\", "/")
    parts = [p for p in norm.split("/") if p]
    if not parts or any(p in (".", "..") or ":" in p for p in parts):
        raise ValueError(f"Unsafe archive member path: {rel_posix!r}")
    dst = (out_root / pathlib.Path(*parts)).resolve()
    if not dst.is_relative_to(out_root):
        raise ValueError(f"Archive member escapes output directory: {rel_posix!r}")
    return dst


def build_stage(
    out_dir: pathlib.Path,
    source_zip: pathlib.Path | None = None,
    *,
    overwrite: bool = False,
) -> None:
    from ras_commander import RasExamples
    from ras_commander.terrain import RasTerrainModWriter

    out_resolved = out_dir.resolve()
    if source_zip is not None:
        zip_resolved = source_zip.resolve()
        if not zip_resolved.is_file():
            raise FileNotFoundError(f"Source archive not found: {source_zip}")
        if zip_resolved.is_relative_to(out_resolved):
            raise ValueError(
                f"Refusing to stage into {out_dir}: --source-zip ({source_zip}) lies inside the output directory"
            )
        if not zipfile.is_zipfile(zip_resolved):
            raise ValueError(f"Source archive is not a valid zip file: {source_zip}")

    if out_resolved.exists():
        if not out_resolved.is_dir():
            raise ValueError(f"Output path exists and is not a directory: {out_dir}")
        if any(out_resolved.iterdir()):
            if not overwrite:
                raise FileExistsError(
                    f"Output directory is non-empty: {out_dir} (pass --overwrite to replace it)"
                )
            shutil.rmtree(out_resolved)
    out_resolved.mkdir(parents=True, exist_ok=True)

    if source_zip is not None:
        prefix = "2D Sediment Transport/Chippewa_2D/"
        extracted_count = 0
        with zipfile.ZipFile(source_zip) as zf:
            for info in zf.infolist():
                if info.filename.startswith(prefix) and not info.is_dir():
                    rel = info.filename[len(prefix) :]
                    dst = _safe_extract_target(out_resolved, rel)
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    dst.write_bytes(zf.read(info.filename))
                    extracted_count += 1
        if extracted_count == 0:
            raise ValueError(f"Source archive {source_zip} contains no entries under {prefix!r}")
    else:
        extracted = RasExamples.extract_project("Chippewa_2D", output_path=out_resolved)
        if pathlib.Path(extracted).resolve() != out_resolved:
            for item in pathlib.Path(extracted).iterdir():
                shutil.move(str(item), str(out_resolved / item.name))

    terrain_hdf = out_resolved / "External Dependencies" / "100ft.hdf"
    rasmap = out_resolved / "Chippewa_2D.rasmap"

    RasTerrainModWriter.add_modification_polygon(
        terrain_hdf_path=terrain_hdf,
        name="Pond_ControlPts",
        polygon_coords=[
            [1025100.0, 7850860.0],
            [1025820.0, 7850880.0],
            [1025800.0, 7851340.0],
            [1025080.0, 7851320.0],
        ],
        elevation_method="boundary_from_terrain",
        control_points=[
            (1025320.0, 7851080.0, 667.0),
            (1025580.0, 7851120.0, 669.5),
            (1025460.0, 7851000.0, 666.0),
        ],
        rasmap_path=rasmap,
        mode="set_value",
        elev_pt_tolerance=20.0,
    )

    levee_pts = np.array(
        [
            [1025200.0, 7852840.0],
            [1025840.0, 7853020.0],
            [1026420.0, 7852940.0],
        ],
        dtype=float,
    )
    levee_seg1 = float(np.hypot(*(levee_pts[1] - levee_pts[0])))
    levee_len = levee_seg1 + float(np.hypot(*(levee_pts[2] - levee_pts[1])))
    RasTerrainModWriter.add_high_ground_modification(
        terrain_hdf_path=terrain_hdf,
        rasmap_path=rasmap,
        name="Levee_FaceCross",
        polyline_points=levee_pts,
        top_width=25.0,
        left_slope=2.0,
        right_slope=2.5,
        max_extent=90.0,
        profile_points=[[0.0, 687.0], [round(levee_seg1, 3), 689.5], [round(levee_len, 3), 688.0]],
        mode="take_higher",
        elev_pt_tolerance=25.0,
    )

    RasTerrainModWriter.add_fill_surface_modification(
        terrain_hdf_path=terrain_hdf,
        rasmap_path=rasmap,
        name="Fill_GroundLine",
        polyline_points=[
            [1025550.0, 7853780.0],
            [1026520.0, 7854020.0],
        ],
        top_width=30.0,
        side_slope=2.0,
        max_extent=85.0,
        elevation=685.0,
        elev_pt_tolerance=25.0,
    )

    RasTerrainModWriter.add_channel_modification(
        terrain_hdf_path=terrain_hdf,
        rasmap_path=rasmap,
        name="Channel_FaceCross",
        polyline_points=[
            [1025480.0, 7854720.0],
            [1026120.0, 7854920.0],
            [1026680.0, 7854810.0],
        ],
        width=35.0,
        depth=8.0,
        left_slope=2.0,
        right_slope=2.0,
        max_extent=110.0,
        elev_pt_tolerance=25.0,
    )

    with h5py.File(terrain_hdf, "a") as f:
        mods = f["Modifications"]
        for i, lname in enumerate(sorted(mods.keys())):
            mods[lname].attrs["Priority"] = np.int32(i)
        next_prio = len(mods.keys())

    _add_const_polygon_layer(terrain_hdf, rasmap, "Polygons_Const", next_prio)
    _add_ellipse_layer(terrain_hdf, rasmap, "Ellipses_FaceCross", next_prio + 1)
    _add_shapez_polygon_layer(terrain_hdf, rasmap, "Polygons_ShapeZ", next_prio + 2)
    _add_multipart_polygon_layer(terrain_hdf, rasmap, "Polygons_MultiPart", next_prio + 3)
    _add_rectangle_layer(terrain_hdf, rasmap, "Rectangles_FaceCross", next_prio + 4)
    _add_triangle_layer(terrain_hdf, rasmap, "Triangles_FaceCross", next_prio + 5)
    _add_pier_layer(terrain_hdf, rasmap, "Piers_FaceCross", next_prio + 6)
    _add_tree_layer(terrain_hdf, rasmap, "Trees_FaceCross", next_prio + 7)


def run_native(stage_dir: pathlib.Path, version: str) -> None:
    from ras_commander import RasCmdr, RasPrj, init_ras_project

    os.environ["COMPlus_ThreadPool_ForceMinWorkerThreads"] = "1"
    os.environ["COMPlus_ThreadPool_ForceMaxWorkerThreads"] = "1"
    p02 = stage_dir / "Chippewa_2D.p02"
    txt = p02.read_text(encoding="utf-8", errors="replace")
    for old, new in (
        ("Run Sediment=-1", "Run Sediment= 0"),
        ("Simulation Date=02apr2019,0000,05may2019,2400", "Simulation Date=02apr2019,0000,02apr2019,0600"),
    ):
        if txt.count(old) != 1:
            raise RuntimeError(f"{p02.name} must contain exactly one {old!r}")
        txt = txt.replace(old, new)
    p02.write_text(txt, encoding="utf-8")
    rp = RasPrj()
    init_ras_project(stage_dir, version, ras_object=rp, hide_intro=True)
    ok = RasCmdr.compute_plan("02", ras_object=rp, force_rerun=True, clear_geompre=True, force_geompre=True)
    if not ok:
        raise RuntimeError(f"HEC-RAS {version} compute_plan('02') failed")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("output_dir", type=pathlib.Path)
    ap.add_argument("--source-zip", type=pathlib.Path, default=None)
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="replace an existing non-empty output directory",
    )
    ap.add_argument("--run-native", action="store_true")
    ap.add_argument("--version", default="7.0.2")
    args = ap.parse_args()
    build_stage(args.output_dir, args.source_zip, overwrite=args.overwrite)
    if args.run_native:
        run_native(args.output_dir, args.version)


if __name__ == "__main__":
    main()
