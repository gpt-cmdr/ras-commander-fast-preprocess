"""Synthetic tests for mesh extraction and cold-chain comparison."""

import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import h5py
import numpy as np

import cold_chain_hdf as mesh


class ExtractTests(unittest.TestCase):
    def test_collision_retains_file_created_after_precheck(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            reference = directory / "reference.hdf"
            output = directory / "handoff.mesh.hdf"
            with h5py.File(reference, "w") as file:
                collection = file.create_group(mesh.AREAS)
                collection["Attributes"] = np.array([(b"Area",)], dtype=[("Name", "S16")])
                for name in mesh.COLLECTION_DATASETS:
                    collection[name] = [0]
                area = collection.create_group("Area")
                for name in mesh.AREA_DATASETS:
                    area[name] = [0]
                for name in mesh.AREA_ATTRIBUTES:
                    area.attrs[name] = 0

            check_mesh = mesh.check_mesh

            def create_competing_output(file, areas):
                check_mesh(file, areas)
                output.write_bytes(b"earlier writer")

            with patch.object(mesh, "check_mesh", side_effect=create_competing_output):
                with self.assertRaises(FileExistsError):
                    mesh.extract(reference, output)

            self.assertEqual(output.read_bytes(), b"earlier writer")
            self.assertEqual(set(directory.iterdir()), {output, reference})


class CompareTests(unittest.TestCase):
    def test_dataset_creation_property_differences_fail_comparison(self):
        base = {"chunks": (2,), "maxshape": (None,), "compression": "gzip", "compression_opts": 1}
        cases = {
            "chunks": {"chunks": (4,)},
            "maxshape": {"maxshape": (8,)},
            "compression": {"compression": None, "compression_opts": None},
            "compression_opts": {"compression_opts": 2},
            "shuffle": {"shuffle": True},
            "fletcher32": {"fletcher32": True},
        }
        with tempfile.TemporaryDirectory() as temp:
            reference = Path(temp) / "reference.hdf"
            product = Path(temp) / "product.hdf"
            data = np.arange(8, dtype="<i4")
            with h5py.File(reference, "w") as f:
                f.create_dataset("test", data=data, **base)
            for field, changes in cases.items():
                with self.subTest(field=field):
                    with h5py.File(product, "w") as f:
                        f.create_dataset("test", data=data, **(base | changes))
                    report = mesh.compare(reference, product)
                    self.assertFalse(report["identical"])
                    self.assertEqual(report["dataset_creation"]["differences"], 1)
                    diff, = report["differences"]
                    self.assertIn(field, diff["fields"])

    def test_raw_datatype_message_is_part_of_dataset_comparison(self):
        for dtype in ("<i4", [("stage", "<f4"), ("flag", "u1")]):
            with self.subTest(dtype=dtype), tempfile.TemporaryDirectory() as temp:
                reference = Path(temp) / "legacy.hdf"
                product = Path(temp) / "modern.hdf"
                data = np.zeros(2, dtype=dtype)
                for path, libver in ((reference, "earliest"), (product, "latest")):
                    with h5py.File(path, "w", libver=libver) as f:
                        f.create_dataset("test", data=data)
                report = mesh.compare(reference, product)
                self.assertFalse(report["identical"])
                self.assertEqual(report["dataset_creation"]["differences"], 1)
                field = report["differences"][0]["fields"]["datatype_message_hex"]
                self.assertNotEqual(field["reference"], field["product"])

    def test_raw_attribute_datatype_detects_equivalent_compound_reencoding(self):
        with tempfile.TemporaryDirectory() as temp:
            reference = Path(temp) / "legacy.hdf"
            product = Path(temp) / "modern.hdf"
            data = np.array([(7,)], dtype=[("Value", "<i4")])
            for path, libver in ((reference, "earliest"), (product, "latest")):
                with h5py.File(path, "w", libver=libver) as f:
                    f.attrs.create("Numbers", data)
            report = mesh.compare(reference, product)
            self.assertFalse(report["identical"])
            self.assertEqual(report["attribute_datatype_differences"], 1)
            self.assertEqual(report["differences"][0]["reason"], "attribute datatype message")

    def test_group_creation_flags_and_raw_alias_visit_order(self):
        with tempfile.TemporaryDirectory() as temp:
            reference = Path(temp) / "reference.h5"
            product = Path(temp) / "product.h5"
            for path, track in ((reference, False), (product, True)):
                with h5py.File(path, "w") as file:
                    geom = file.create_group("Geometry", track_order=track)
                    preprocess = geom.create_group("GeomPreprocess")
                    tables = geom.create_group("Cross Sections").create_group("Property Tables")
                    tables.create_dataset("Cell Info", data=[1])
                    preprocess["Property Tables"] = tables

            report = mesh.compare(reference, product)
            self.assertFalse(report["identical"])
            self.assertEqual(report["group_link_order"]["differences"], 1)
            self.assertEqual(report["hard_link_alias_differences"], 0)
            visits = report["canonical_visits"]
            self.assertEqual(visits["differences"], 2)
            canonical = "Geometry/Cross Sections/Property Tables"
            alias = "Geometry/GeomPreprocess/Property Tables"
            self.assertEqual(visits["reference"]["visititems"][canonical], canonical)
            self.assertEqual(visits["product"]["visititems"][canonical], canonical)
            self.assertEqual(visits["reference"]["group_keys"][canonical], canonical)
            self.assertEqual(visits["product"]["group_keys"][canonical], alias)

    def test_only_shared_property_table_objects_match_native_links_and_fills(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / name for name in ("reference.hdf", "product.hdf"))
            target = "Geometry/Cross Sections/Property Tables"
            alias = "Geometry/GeomPreprocess/Property Tables"
            tables = ("Cell Info", "Cell Value", "XSEC Info", "XSEC Value")
            for path in (reference, product):
                with h5py.File(path, "w") as file:
                    group = file.create_group(target)
                    for name in tables:
                        dtype = "<i4" if name.endswith("Info") else "<f4"
                        fill = (
                            np.iinfo(np.int32).min if dtype == "<i4"
                            else np.array(0xffc00000, dtype="<u4").view("<f4")[()]
                        )
                        group.create_dataset(name, data=np.zeros(1, dtype), fillvalue=fill)
                    parent, name = alias.rsplit("/", 1)
                    dest = file.create_group(parent)
                    if path == reference:
                        dest[name] = group
                    else:
                        file.copy(group, dest, name=name)

            copied = mesh.compare(reference, product)
            self.assertFalse(copied["identical"])
            self.assertEqual(copied["fill_value_differences"], 0)
            self.assertEqual(copied["hard_link_alias_differences"], 5)
            self.assertEqual(
                {row["object"] for row in copied["differences"]},
                {alias, *(f"{alias}/{name}" for name in tables)},
            )
            with h5py.File(product, "r+") as file:
                del file[alias]
                file[alias] = file[target]
                for name in tables:
                    self.assertEqual(
                        h5py.h5o.get_info(file[f"{target}/{name}"].id).addr,
                        h5py.h5o.get_info(file[f"{alias}/{name}"].id).addr,
                    )

            linked = mesh.compare(reference, product)
            self.assertTrue(linked["identical"])
            self.assertEqual(linked["fill_value_pairs"], 8)
            self.assertEqual(linked["fill_value_differences"], 0)
            self.assertEqual(linked["hard_link_alias_pairs"], 5)
            self.assertEqual(linked["hard_link_alias_differences"], 0)

    def test_detects_retargeted_soft_links_to_identical_payloads(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / name for name in ("reference.hdf", "product.hdf"))
            for path in (reference, product):
                with h5py.File(path, "w") as file:
                    group = file.create_group("Area")
                    for name in ("A", "B"):
                        group.create_dataset(name, data=[0], dtype="<i4", fillvalue=-9)
                    group["Relative"] = h5py.SoftLink("./A" if path == reference else "./B")
                    file["GroupAlias"] = h5py.SoftLink("/Area")
                    file["Chained"] = h5py.SoftLink("/GroupAlias/Relative")

            same = mesh.compare(reference, reference)
            self.assertTrue(same["identical"])
            self.assertEqual(same["link_graph"]["alias_paths_compared"], 6)
            changed = mesh.compare(reference, product)
            self.assertFalse(changed["identical"])
            self.assertEqual(changed["fill_value_differences"], 0)
            self.assertEqual(changed["link_graph"]["link_differences"], 2)
            self.assertEqual(changed["link_graph"]["reference_soft_links"]["Chained"], "/GroupAlias/Relative")
            self.assertEqual(changed["link_graph"]["product_soft_links"]["GroupAlias/Relative"], "./B")
            self.assertGreater(changed["link_graph"]["alias_differences"], 0)
            self.assertEqual(
                {row["reason"] for row in changed["differences"]},
                {"link type or target", "object alias identity"},
            )

    def test_detects_hard_link_replaced_with_soft_link_to_same_object(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / name for name in ("reference.hdf", "product.hdf"))
            for path in (reference, product):
                with h5py.File(path, "w") as file:
                    dataset = file.create_dataset("Canonical", data=[0], dtype="<i4", fillvalue=-9)
                    file["Alias"] = dataset if path == reference else h5py.SoftLink("/Canonical")
            changed = mesh.compare(reference, product)
            self.assertFalse(changed["identical"])
            self.assertEqual(changed["fill_value_differences"], 0)
            self.assertEqual(changed["link_graph"]["alias_differences"], 0)
            self.assertEqual(changed["link_graph"]["link_differences"], 1)
            self.assertEqual(changed["differences"][0]["object"], "Alias")

    def test_fails_closed_for_dangling_cyclic_and_external_links(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name, target, error in (
                ("dangling", h5py.SoftLink("/missing"), "dangling HDF soft-link target"),
                ("loop", h5py.SoftLink("/loop/child"), "cyclic HDF soft-link target"),
                ("group-cycle", h5py.SoftLink("/"), "cyclic HDF group"),
                ("external", h5py.ExternalLink("other.hdf", "/data"), "unsupported HDF link"),
            ):
                with self.subTest(name=name):
                    path = Path(tmp) / f"{name}.hdf"
                    with h5py.File(path, "w") as file:
                        file[name] = target
                    with self.assertRaisesRegex(ValueError, error):
                        mesh.compare(path, path)

    def test_root_scope_matches_default_and_subtree_stays_scoped(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / n for n in ("reference.hdf", "product.hdf"))
            for path in (reference, product):
                with h5py.File(path, "w") as f:
                    f["Geometry/Values"] = [1]
                    f["Outside"] = [1 if path == reference else 2]
                    f.attrs["Root Attribute"] = 1 if path == reference else 2
            default = mesh.compare(reference, product)
            self.assertEqual(mesh.compare(reference, product, scope="/"), default)
            self.assertFalse(default["identical"])
            self.assertTrue(mesh.compare(reference, product, scope="/Geometry")["identical"])

    def test_observational_allowlist_requires_two_valid_timestamps(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / n for n in ("reference.hdf", "product.hdf"))
            pairs = [
                (b"29Feb2024 23:59:59", b"01Mar2024 00:00:00", True),
                (b"29Feb2025 00:00:00", b"28Feb2025 00:00:00", False),
                (b"28Feb2025 00:00:00", b"29Feb2025 00:00:00", False),
                (b"01Jan2024 00:00:00", b"01Jan2024 24:00:00", False),
                (b"01Jan2024 00:60:00", b"01Jan2024 00:00:60", False),
                (b"30Apr2024 00:00:00", b"31Apr2024 00:00:00", False),
            ]
            for left, right, valid in pairs:
                with self.subTest(left=left, right=right):
                    for path, value in ((reference, left), (product, right)):
                        with h5py.File(path, "w") as file:
                            file.create_group("Geometry").attrs["Geometry Time"] = np.bytes_(value)
                    strict = mesh.compare(reference, product)
                    self.assertFalse(strict["identical"])
                    allowed = mesh.compare(reference, product, allow_observational=True)
                    self.assertEqual(allowed["identical"], valid)
                    self.assertEqual(bool(allowed["observational_timestamp_differences"]), valid)

    def test_comparison_refuses_if_either_input_changes(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / n for n in ("reference.hdf", "product.hdf"))
            for changed in (reference, product):
                with self.subTest(changed=changed):
                    for path in (reference, product):
                        with h5py.File(path, "w") as f:
                            f["Values"] = [1]
                    scan = mesh.hdf_graph

                    def change_after_scan(file):
                        graph = scan(file)
                        with changed.open("ab") as out:
                            out.write(b"changed while comparison was open")
                        return graph

                    with patch.object(mesh, "hdf_graph", side_effect=change_after_scan):
                        with self.assertRaisesRegex(ValueError, "comparison input changed"):
                            mesh.compare(reference, product)

    def test_streaming_sha_and_compare_work_without_file_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample.hdf"
            with h5py.File(path, "w") as f:
                f["Values"] = np.arange(1 << 19, dtype="<i4")
            expected = hashlib.sha256(path.read_bytes()).hexdigest()
            with patch.object(hashlib, "file_digest", None, create=True):
                self.assertEqual(mesh.sha256(path), expected)
                report = mesh.compare(path, path)
            self.assertTrue(report["identical"])
            self.assertEqual(report["reference_sha256"], expected)
            self.assertEqual(report["product_sha256"], expected)

    def test_fill_values_compare_by_definition_and_bits(self):
        with tempfile.TemporaryDirectory() as tmp:
            reference, product = (Path(tmp) / name for name in ("reference.hdf", "product.hdf"))
            negative_nan = np.array(0xffc00000, dtype="<u4").view("<f4")[()]
            positive_nan = np.array(0x7fc00000, dtype="<u4").view("<f4")[()]
            with h5py.File(reference, "w") as file:
                file.create_dataset("float", data=np.zeros(1, "<f4"), fillvalue=negative_nan)
                file.create_dataset("int", data=np.zeros(1, "<i4"))
            with h5py.File(product, "w") as file:
                file.create_dataset("float", data=np.zeros(1, "<f4"), fillvalue=positive_nan)
                file.create_dataset("int", data=np.zeros(1, "<i4"), fillvalue=0)

            self.assertTrue(mesh.compare(reference, reference)["identical"])
            report = mesh.compare(reference, product, allow_observational=True)
            self.assertFalse(report["identical"])
            self.assertEqual(report["dataset_pairs"], 2)
            self.assertEqual(report["fill_value_pairs"], 2)
            self.assertEqual(report["fill_value_differences"], 2)
            self.assertEqual(
                [(row["reference"]["bytes"], row["product"]["bytes"])
                 for row in report["differences"]],
                [("0000c0ff", "0000c07f"), ("00000000", "00000000")],
            )
            self.assertEqual(
                [row["reason"] for row in report["differences"]],
                ["dataset fill value", "dataset fill value"],
            )


if __name__ == "__main__":
    unittest.main()
