"""Regression tests for the 2D culvert bundle writer."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

from write_back import BARREL_DTYPE, BARREL_GROUP, FILE_VERSION, write_back


class BarrelCellWriteBack(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        self.source = root / "source.g01.hdf"
        self.output = root / "output.g01.hdf"
        self.bundle = root / "bundle"
        self.bundle.mkdir()
        with h5py.File(self.source, "w") as source:
            source.attrs["File Version"] = np.bytes_(FILE_VERSION)
            source.create_dataset(f"{BARREL_GROUP}/Retained", data=[7])
        self.original = hashlib.sha256(self.source.read_bytes()).digest()
        self.expected = {
            "Upstream Cells": np.array([(2, 5, 6, 23, 0.0, 2.5)], dtype=BARREL_DTYPE),
            "Downstream Cells": np.array([(2, 5, 6, 47, 0.0, 2.5)], dtype=BARREL_DTYPE),
        }
        self.entries = []
        for index, (name, array) in enumerate(self.expected.items()):
            filename = f"dataset-{index}.bin"
            array.tofile(self.bundle / filename)
            self.entries.append({
                "name": name, "file": filename, "shape": array.shape,
                "dtype": array.dtype.descr, "qualified": True,
            })

    def save_manifest(self, entries):
        (self.bundle / "manifest.json").write_text(json.dumps({
            "group": BARREL_GROUP, "geometry": str(self.source), "datasets": entries,
        }), encoding="utf-8")

    def test_round_trip_preserves_schema_records_and_source(self):
        self.save_manifest(self.entries)
        self.assertEqual(write_back(self.bundle, self.output), sorted(self.expected))
        with h5py.File(self.output, "r") as output:
            for name, expected in self.expected.items():
                ds = output[f"{BARREL_GROUP}/{name}"]
                self.assertEqual(ds.dtype, expected.dtype)
                self.assertEqual(ds.shape, expected.shape)
                self.assertEqual(ds[()].tobytes(), expected.tobytes())
                self.assertEqual(ds.chunks, (1,))
                self.assertEqual(ds.maxshape, (None,))
                self.assertEqual((ds.compression, ds.compression_opts), ("gzip", 1))
                self.assertEqual(ds.fillvalue.tobytes(), bytes(24))
                self.assertEqual(list(ds.attrs), [])
            self.assertEqual(output[f"{BARREL_GROUP}/Retained"][()].tolist(), [7])
        self.assertEqual(hashlib.sha256(self.source.read_bytes()).digest(), self.original)

    def test_partial_bundle_is_refused_before_creating_output(self):
        self.save_manifest(self.entries[:1])
        with self.assertRaisesRegex(ValueError, "both nonempty tables"):
            write_back(self.bundle, self.output)
        self.assertFalse(self.output.exists())
        self.assertEqual(hashlib.sha256(self.source.read_bytes()).digest(), self.original)


if __name__ == "__main__":
    unittest.main()
