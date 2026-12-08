"""Fixture-free checks for materializing a culvert rating bundle."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from scripts.xs_tables import structure_write_back as writer


class StructureWriteBackTest(unittest.TestCase):
    def test_creates_culvert_rating_group_from_authored_metadata(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            source = root / "source.g01.hdf"
            output = root / "output.g01.hdf"
            name = "R, Reach (20)"
            with h5py.File(source, "w") as hdf:
                hdf.attrs["File Version"] = np.bytes_(writer.FILE_VERSION)
                rows = np.array(
                    [(b"Culvert", name.encode(), b"06Dec2026 12:43:00", 4)],
                    dtype=[("Type", "S12"), ("Groupname", "S40"), ("Last Edited", "S18"), ("SNN ID", "<i4")],
                )
                hdf.create_dataset(f"{writer.STRUCTURES}/Attributes", data=rows)
                self.assertNotIn(writer.TABLES, hdf)
            info = np.array([[0, 2], [2, 1]], dtype="<i4")
            values = np.array([[0, 10], [2, 12], [2, 12]], dtype="<f4")
            info.tofile(root / "info.bin")
            values.tofile(root / "values.bin")
            manifest = {
                "kind": writer.KIND,
                "geometry_hdf": str(source),
                "structures": [{
                    "structure": name,
                    "info": {"file": "info.bin", "shape": [2, 2]},
                    "values": {"file": "values.bin", "shape": [3, 2]},
                    "max_submerged_points": 1,
                }],
            }
            (root / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
            receipt = writer.write_back(source, root, output)
            self.assertEqual(len(receipt["datasets_written"]), 2)
            self.assertEqual(
                receipt["output_sha256"], hashlib.sha256(output.read_bytes()).hexdigest()
            )
            with h5py.File(output, "r") as hdf:
                families = hdf[writer.TABLES]
                rating = families[name]
                self.assertEqual(families.attrs["NRCF"], 1)
                self.assertEqual(rating.attrs["SSN ID"], 4)
                self.assertEqual(rating.attrs["Number Curves"], 2)
                np.testing.assert_array_equal(rating["Info"][()], info)
                np.testing.assert_array_equal(rating["Values"][()], values)
            with h5py.File(source, "r") as hdf:
                self.assertNotIn(writer.TABLES, hdf)

    def test_refuses_bundle_when_authored_plan_or_geometry_changes(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            source = root / "source.g01.hdf"
            plan = root / "source.p01"
            geom = root / "source.g01"
            plan.write_text("Geom File=g01\nFlow File=u01\nUNET WFX= 1\n", encoding="utf-8")
            geom.write_text("Geom Title=Source\n", encoding="utf-8")
            name = "R, Reach (20)"
            with h5py.File(source, "w") as hdf:
                hdf.attrs["File Version"] = np.bytes_(writer.FILE_VERSION)
                rows = np.array(
                    [(b"Culvert", name.encode(), b"06Dec2026 12:43:00", 4)],
                    dtype=[("Type", "S12"), ("Groupname", "S40"), ("Last Edited", "S18"), ("SNN ID", "<i4")],
                )
                hdf.create_dataset(f"{writer.STRUCTURES}/Attributes", data=rows)
            info = np.array([[0, 2], [2, 1]], dtype="<i4")
            values = np.array([[0, 10], [2, 12], [2, 12]], dtype="<f4")
            info.tofile(root / "info.bin")
            values.tofile(root / "values.bin")
            manifest = {
                "kind": writer.KIND,
                "geometry_hdf": str(source),
                "authored_inputs": {
                    "plan": str(plan),
                    "plan_sha256": hashlib.sha256(plan.read_bytes()).hexdigest(),
                    "text_geometry": str(geom),
                    "text_geometry_sha256": hashlib.sha256(geom.read_bytes()).hexdigest(),
                },
                "structures": [{
                    "structure": name,
                    "info": {"file": "info.bin", "shape": [2, 2]},
                    "values": {"file": "values.bin", "shape": [3, 2]},
                    "max_submerged_points": 1,
                }],
            }
            (root / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

            ok_out = root / "ok.g01.hdf"
            receipt = writer.write_back(source, root, ok_out)
            self.assertIn("authored plan and text geometry match captured hashes", receipt["target_checks"])
            self.assertTrue(ok_out.is_file())

            # Mutating UNET WFX in the plan after capture must refuse write-back without writing output.
            plan.write_text("Geom File=g01\nFlow File=u01\nUNET WFX= 2\n", encoding="utf-8")
            stale_plan_out = root / "stale_plan.g01.hdf"
            with self.assertRaisesRegex(ValueError, "authored culvert input changed.*plan"):
                writer.write_back(source, root, stale_plan_out)
            self.assertFalse(stale_plan_out.exists())

            # Restore plan, mutate sibling text geometry -> must also refuse.
            plan.write_text("Geom File=g01\nFlow File=u01\nUNET WFX= 1\n", encoding="utf-8")
            geom.write_text("Geom Title=Edited\n", encoding="utf-8")
            stale_geom_out = root / "stale_geom.g01.hdf"
            with self.assertRaisesRegex(ValueError, "authored culvert input changed.*text_geometry"):
                writer.write_back(source, root, stale_geom_out)
            self.assertFalse(stale_geom_out.exists())
