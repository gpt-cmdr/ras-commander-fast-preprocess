"""Run with python -m unittest discover -s scripts/regions_r2."""

import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hdf_writeback import (
    LAND_COVER_GROUP,
    STORAGE_INFILTRATION_COLUMNS,
    STORAGE_POLYGON_AREA,
    ValidationError,
    sha256,
    storage_polygon_inputs_sha256,
    validate_storage_associations,
    write_back,
)


def native_compound(group, name, values):
    """Make HEC-RAS-style NULLTERM file strings with no reserved terminator."""
    dtype = h5py.h5t.py_create(values.dtype)
    native = h5py.h5t.create(h5py.h5t.COMPOUND, values.dtype.itemsize)
    for i, field in enumerate(values.dtype.names):
        field_type = dtype.get_member_type(i)
        if field_type.get_class() == h5py.h5t.STRING:
            field_type.set_strpad(h5py.h5t.STR_NULLTERM)
        native.insert(field.encode(), values.dtype.fields[field][1], field_type)
    dataset = h5py.h5d.create(group.id, name.encode(), native, h5py.h5s.create_simple(values.shape))
    dataset.write(h5py.h5s.ALL, h5py.h5s.ALL, values, mtype=native)


class RegionWritebackTest(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.target = self.root / "geometry.g01.hdf"
        self.bundle = self.root / "bundle"
        self.bundle.mkdir()
        self.version = "HEC-RAS 7.0.2 October 2026"
        name = "O'Neil"
        self.arrays = {
            "Attributes": np.array([(name.encode(), b"AREA")], dtype=[("Name", "S6"), ("2D Area Name", "S4")]),
            "Calibration Table": np.array(
                [(b"GRASS", 0.03, np.float32(np.nan))],
                dtype=[("Land Cover Name", "S5"), ("Base Manning's n Value", "<f4"), (name, "<f4")],
            ),
            "External Faces": np.array([(0, 1)], dtype=[("Region ID", "<i4"), ("Face Index", "<i4")]),
            "Internal Cells": np.array([(0, 0), (0, 1)], dtype=[("Region ID", "<i4"), ("Cell Index", "<i4")]),
            "Internal Faces": np.empty(0, dtype=[("Region ID", "<i4"), ("Face Index", "<i4")]),
            "Polygon Info": np.array([[0, 4, 0, 1]], dtype="<i4"),
            "Polygon Parts": np.array([[0, 4]], dtype="<i4"),
            "Polygon Points": np.array([[0, 0], [0, 1], [1, 0], [0, 0]], dtype="<f8"),
        }
        with h5py.File(self.target, "w") as f:
            f.attrs["File Version"] = np.bytes_(self.version)
            group = f.create_group(LAND_COVER_GROUP)
            f["Geometry"].attrs["Complete Geometry"] = np.bytes_("True")
            mesh = f.create_group("Geometry/2D Flow Areas/AREA")
            mesh.create_dataset("Cells Face and Orientation Info", shape=(2, 2), dtype="<i4")
            mesh.create_dataset("Faces FacePoint Indexes", shape=(3, 2), dtype="<i4")
            for ds, values in self.arrays.items():
                if ds in {"Attributes", "Calibration Table"}:
                    native_compound(group, ds, values)
                elif ds == "Internal Cells":
                    group.create_dataset(ds, data=values[:1], maxshape=(None,))
                else:
                    group.create_dataset(ds, data=values)

    def make_bundle(self):
        manifest = {"file_version": self.version, "areas": [], "datasets": [], "geometry_datasets": []}
        for i, (name, arr) in enumerate(self.arrays.items()):
            filename = f"dataset-{i}.bin"
            arr.tofile(self.bundle / filename)
            manifest["geometry_datasets"].append({
                "dataset": f"{LAND_COVER_GROUP}/{name}", "file": filename, "shape": arr.shape,
                "dtype": repr(arr.dtype.descr) if arr.dtype.names else arr.dtype.str,
            })
        (self.bundle / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    def test_exact_compound_strings_and_membership_resize(self):
        self.make_bundle()
        receipt = write_back(self.target, self.bundle)
        self.assertEqual(receipt["datasets_written"], 8)
        self.assertEqual(receipt["datasets_changed"], [f"{LAND_COVER_GROUP}/Internal Cells"])
        self.assertEqual(receipt["untouched_datasets_changed"], [])
        self.assertTrue(Path(receipt["backup"]).is_file())
        with h5py.File(self.target, "r") as f:
            for name, expected in self.arrays.items():
                dataset = f[f"{LAND_COVER_GROUP}/{name}"]
                self.assertEqual(dataset.shape, expected.shape, name)
                self.assertEqual(dataset[()].tobytes(), expected.tobytes(), name)
            attrs_type = f[f"{LAND_COVER_GROUP}/Attributes"].id.get_type()
            self.assertEqual(attrs_type.get_member_type(0).get_strpad(), h5py.h5t.STR_NULLTERM)

    def test_legacy_66_requires_matching_2d_bundle_and_native_layout(self):
        legacy = "HEC-RAS 6.6 September 2024"
        with h5py.File(self.target, "r+") as f:
            f.attrs["File Version"] = np.bytes_(legacy)
        self.make_bundle()
        path = self.bundle / "manifest.json"
        manifest = json.loads(path.read_text(encoding="utf-8"))
        manifest["areas"] = [{"area": "AREA"}]
        values = np.array([0.03, 0.03], dtype="<f4")
        values.tofile(self.bundle / "n.bin")
        manifest["datasets"] = [{
            "area": "AREA", "dataset": "Cells Center Manning's n",
            "dtype": "<f4", "shape": [2], "file": "n.bin",
        }]

        def refused(reason):
            path.write_text(json.dumps(manifest), encoding="utf-8")
            before = sha256(self.target)
            with self.assertRaisesRegex(ValidationError, reason):
                write_back(self.target, self.bundle)
            self.assertEqual(sha256(self.target), before)

        refused("matching 2D bundle")
        manifest["file_version"] = legacy
        manifest["pipe_bundle"] = "pipes"
        refused("only supports qualified 2D")
        del manifest["pipe_bundle"]
        with h5py.File(self.target, "r+") as f:
            f.create_dataset("Geometry/2D Flow Areas/AREA/Faces Profile Info", shape=(3, 2), dtype="<i4")
        refused("requires the native 6.6 layout")

    def test_invalid_membership_leaves_target_unchanged(self):
        self.arrays["Internal Cells"]["Cell Index"][1] = 2
        self.make_bundle()
        before = sha256(self.target)
        with self.assertRaisesRegex(ValidationError, "invalid Cell Index"):
            write_back(self.target, self.bundle)
        self.assertEqual(sha256(self.target), before)


class StorageAssociationWritebackTest(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name).resolve()
        self.target = self.root / "geometry.g01.hdf"
        self.family = "Infiltration"
        self.group = f"Geometry/Storage Areas/{self.family}"
        reference = r"Layers\\infiltration.hdf"
        fallback = self.root / "External Dependencies"
        fallback.mkdir()
        self.layer = fallback / "infiltration.hdf"
        self.soil = fallback / "soils.hdf"
        with h5py.File(self.layer, "w") as f:
            f.attrs["LC Type"] = "InfiltrationDeficitConstantLoss"
            f.attrs["Virtual Dependencies"] = [np.bytes_("soils.hdf")]
        with h5py.File(self.soil, "w"):
            pass
        self.raster = self.soil.with_suffix(".tif")
        self.raster.write_bytes(b"test raster")

        def record(path):
            return {
                "logical": path.relative_to(self.root).as_posix(),
                "resolved": path.resolve().relative_to(self.root).as_posix(),
                "sha256": sha256(path),
            }

        self.record = record
        self.graph = {
            "reference_file": None, "layer": record(self.layer), "dependency": record(self.soil),
            "raster": record(self.raster), "raster_aux": None,
        }
        self.manifest = {"storage_area_association_inputs": {
            "references": {self.family: reference},
            "sources": {self.family: self.graph},
        }}
        self.arrays = {
            STORAGE_POLYGON_AREA: np.array([1.0]),
            f"{self.group}/Classification Info": np.array([[0, 1]], dtype="<i4"),
            f"{self.group}/Classification Value IDs": np.array([1], dtype="<i4"),
            f"{self.group}/Classification Value Fractions": np.array([1.0], dtype="<f4"),
            **{f"{self.group}/{name}": np.array([1.0], dtype="<f4")
               for name in STORAGE_INFILTRATION_COLUMNS["InfiltrationDeficitConstantLoss"]},
        }
        with h5py.File(self.target, "w") as f:
            group = f.create_group(self.group)
            for owner in (f["Geometry"], group):
                owner.attrs[f"{self.family} Filename"] = reference
            f["Geometry/Storage Areas/Attributes"] = np.zeros(1)
            for path, values in self.arrays.items():
                f[path] = values

    def validate(self):
        with h5py.File(self.target, "r") as f:
            return validate_storage_associations(self.arrays, f, self.target, self.manifest)

    def test_fallback_is_verified_and_new_direct_source_is_refused(self):
        self.assertTrue(self.validate())
        direct = self.root / "Layers" / self.layer.name
        direct.parent.mkdir()
        shutil.copyfile(self.layer, direct)
        with self.assertRaisesRegex(ValidationError, "layer source binding changed"):
            self.validate()

    def test_changed_dependency_is_refused(self):
        with h5py.File(self.soil, "r+") as f:
            f.attrs["Updated"] = True
        with self.assertRaisesRegex(ValidationError, "dependency storage-area association source changed"):
            self.validate()

    def test_retargeted_dependency_symlink_is_refused_with_identical_bytes(self):
        original, other = (self.soil.with_name(name) for name in ("original.hdf", "other.hdf"))
        self.soil.rename(original)
        shutil.copyfile(original, other)
        try:
            self.soil.symlink_to(original)
        except OSError as error:
            self.skipTest(f"symlink creation unavailable: {error}")
        self.graph["dependency"] = self.record(self.soil)
        self.assertTrue(self.validate())
        self.soil.unlink()
        self.soil.symlink_to(other)
        with self.assertRaisesRegex(ValidationError, "dependency source binding changed"):
            self.validate()

    def test_two_dependency_curve_number_requires_both_ordered_sources(self):
        cover = self.soil.with_name("cover.hdf")
        raster = cover.with_suffix(".tif")
        aux = raster.with_name(raster.name + ".aux.xml")
        with h5py.File(cover, "w"):
            pass
        raster.write_bytes(b"cover raster")
        aux.write_bytes(b"aux")
        with h5py.File(self.layer, "r+") as f:
            f.attrs["LC Type"] = "InfiltrationSCSCurveNumber"
            f.attrs["Virtual Dependencies"] = [np.bytes_("soils.hdf"), np.bytes_("cover.hdf")]
        self.graph["layer"] = self.record(self.layer)
        self.graph["second_dependency"] = {
            "layer": self.record(cover), "raster": self.record(raster), "raster_aux": self.record(aux),
        }
        with h5py.File(self.target, "r+") as f:
            for column in STORAGE_INFILTRATION_COLUMNS["InfiltrationDeficitConstantLoss"]:
                path = f"{self.group}/{column}"
                del f[path]
                del self.arrays[path]
            for column in STORAGE_INFILTRATION_COLUMNS["InfiltrationSCSCurveNumber"]:
                path = f"{self.group}/{column}"
                self.arrays[path] = np.array([1.0], dtype="<f4")
                f[path] = self.arrays[path]
        self.assertTrue(self.validate())
        raster.write_bytes(b"changed second source")
        with self.assertRaisesRegex(ValidationError, "second raster storage-area association source changed"):
            self.validate()

    def test_green_ampt_bundle_round_trips_all_association_datasets(self):
        kind = "InfiltrationGreenAmpt"
        with h5py.File(self.layer, "r+") as f:
            f.attrs["LC Type"] = kind
        self.graph["layer"] = self.record(self.layer)
        with h5py.File(self.target, "r+") as f:
            f.attrs["File Version"] = np.bytes_("HEC-RAS 7.0.2 October 2026")
            f.attrs["Units System"] = np.bytes_("US Customary")
            f.attrs["Projection"] = np.bytes_(
                'PROJCS["Example",UNIT["Foot_US",0.3048006096012192]]'
            )
            f["Geometry"].attrs["Complete Geometry"] = np.bytes_("True")
            storage = f["Geometry/Storage Areas"]
            storage["Polygon Info"] = np.array([[0, 4, 0, 1]], dtype="<i4")
            storage["Polygon Parts"] = np.array([[0, 4]], dtype="<i4")
            storage["Polygon Points"] = np.array([[0, 0], [0, 1], [1, 0], [0, 0]], dtype="<f8")
            for column in STORAGE_INFILTRATION_COLUMNS["InfiltrationDeficitConstantLoss"]:
                path = f"{self.group}/{column}"
                del f[path]
                del self.arrays[path]
            for column in STORAGE_INFILTRATION_COLUMNS[kind]:
                path = f"{self.group}/{column}"
                self.arrays[path] = np.array([1.0], dtype="<f4")
                f[path] = np.array([0.0], dtype="<f4")
            polygon_sha = storage_polygon_inputs_sha256(f)
        self.manifest.update(areas=[], datasets=[], geometry_datasets=[])
        bundle = self.root / "bundle"
        bundle.mkdir()
        for ix, (path, values) in enumerate(self.arrays.items()):
            file = f"{ix}.bin"
            values.tofile(bundle / file)
            self.manifest["geometry_datasets"].append({
                "dataset": path, "dtype": values.dtype.str, "shape": values.shape, "file": file,
                "source_inputs_sha256": polygon_sha,
            })
        (bundle / "manifest.json").write_text(json.dumps(self.manifest), encoding="utf-8")
        result = write_back(self.target, bundle)
        self.assertEqual(result["datasets_written"], len(self.arrays))
        self.assertEqual(result["untouched_datasets_changed"], [])
        self.assertEqual(len(result["datasets_changed"]), len(STORAGE_INFILTRATION_COLUMNS[kind]))
        with h5py.File(self.target) as f:
            for path, values in self.arrays.items():
                self.assertEqual(f[path][()].tobytes(), values.tobytes(), path)

    def test_qualification_replay_is_comparison_only(self):
        self.manifest["storage_area_association_inputs"]["qualification_replay"] = True
        with self.assertRaisesRegex(ValidationError, "qualification replay is comparison-only"):
            self.validate()

    def test_one_d_storage_associations_are_comparison_only(self):
        self.manifest["one_d"] = {"bundle": "xs"}
        with self.assertRaisesRegex(ValidationError, "1D storage-area associations are comparison-only"):
            self.validate()
        del self.manifest["one_d"]
        with h5py.File(self.target, "r+") as f:
            f["Geometry/Cross Sections/Attributes"] = np.zeros(1)
        with self.assertRaisesRegex(ValidationError, "1D storage-area associations are comparison-only"):
            self.validate()

    def test_target_calibration_is_refused(self):
        with h5py.File(self.target, "r+") as f:
            f.create_group(f"Geometry/{self.family}")
        with self.assertRaisesRegex(ValidationError, "calibration is unsupported"):
            self.validate()

    def test_local_cs_target_is_refused_in_production_write_back(self):
        with h5py.File(self.target, "r+") as f:
            f.attrs["File Version"] = np.bytes_("HEC-RAS 7.0.2 October 2026")
            f.attrs["Units System"] = np.bytes_("US Customary")
            f.attrs["Projection"] = np.bytes_(
                'LOCAL_CS["Example",UNIT["Foot_US",0.3048006096012192]]'
            )
            f["Geometry"].attrs["Complete Geometry"] = np.bytes_("True")
            storage = f["Geometry/Storage Areas"]
            storage["Polygon Info"] = np.array([[0, 4, 0, 1]], dtype="<i4")
            storage["Polygon Parts"] = np.array([[0, 4]], dtype="<i4")
            storage["Polygon Points"] = np.array([[0, 0], [0, 1], [1, 0], [0, 0]], dtype="<f8")
            polygon_sha = storage_polygon_inputs_sha256(f)
        self.manifest.update(areas=[], datasets=[], geometry_datasets=[])
        bundle = self.root / "bundle_local"
        bundle.mkdir()
        for ix, (path, values) in enumerate(self.arrays.items()):
            file = f"{ix}.bin"
            values.tofile(bundle / file)
            self.manifest["geometry_datasets"].append({
                "dataset": path, "dtype": values.dtype.str, "shape": values.shape, "file": file,
                "source_inputs_sha256": polygon_sha,
            })
        (bundle / "manifest.json").write_text(json.dumps(self.manifest), encoding="utf-8")
        with self.assertRaisesRegex(ValidationError, "projected US survey foot CRS"):
            write_back(self.target, bundle)

    def test_projection_unit_scale_and_singleton_array_handling(self):
        from hdf_writeback import _is_projected_us_survey_foot, _scalar_text_attr

        # Valid US survey foot PROJCS passes; metre and international foot are rejected.
        self.assertTrue(_is_projected_us_survey_foot(
            'PROJCS["Example",GEOGCS["G",UNIT["Degree",0.017]],UNIT["Foot_US",0.3048006096012192]]'
        ))
        self.assertFalse(_is_projected_us_survey_foot(
            'PROJCS["Example",UNIT["metre",1.0]]'
        ))
        self.assertFalse(_is_projected_us_survey_foot(
            'PROJCS["Example",UNIT["Foot",0.3048]]'
        ))
        self.assertFalse(_is_projected_us_survey_foot(
            'LOCAL_CS["Example",UNIT["Foot_US",0.3048006096012192]]'
        ))
        # Singleton string array unwraps cleanly; multi-element arrays are rejected.
        attrs = {
            "One": np.array([b'PROJCS["Example",UNIT["Foot_US",0.3048006096012192]]']),
            "Two": np.array([b"a", b"b"]),
        }
        self.assertTrue(_is_projected_us_survey_foot(_scalar_text_attr(attrs, "One")))
        self.assertIsNone(_scalar_text_attr(attrs, "Two"))

    def test_verify_connectivity_skips_prewrite_bytes_only_for_writable_polygon_area(self):
        from hdf_writeback import _verify_connectivity
        from xs_tables.write_back import raw_read

        with h5py.File(self.target, "r+") as f:
            f[STORAGE_POLYGON_AREA][...] = np.array([0.0])
            expected = {STORAGE_POLYGON_AREA: np.array([1.0])}
            conn = {"groups": [], "attributes": []}
            with self.assertRaisesRegex(ValidationError, "native connectivity differs"):
                _verify_connectivity(f, conn, expected, raw_read)
            _verify_connectivity(
                f,
                conn,
                expected,
                raw_read,
                skip_value_check={STORAGE_POLYGON_AREA},
            )


if __name__ == "__main__":
    unittest.main()
