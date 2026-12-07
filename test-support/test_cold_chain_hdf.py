"""Synthetic test for publication of a stripped mesh file."""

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


if __name__ == "__main__":
    unittest.main()
