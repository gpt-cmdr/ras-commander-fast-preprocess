"""Synthetic tests for mesh extraction and cold-chain comparison."""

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
