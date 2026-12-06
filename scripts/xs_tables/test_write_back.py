"""Fixture-free checks for the cross-section write-back input guard."""
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

from scripts.xs_tables import write_back as xs


MANNING = f"{xs.XS}/Manning's n Values"


class CheckTargetTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.source = Path(tmp.name) / "source.hdf"
        self.target = Path(tmp.name) / "target.hdf"
        for path in (self.source, self.target):
            with h5py.File(path, "w") as f:
                f.attrs["File Version"] = xs.FILE_VERSION
                f.attrs["Units System"] = "US Customary"
                attrs = np.array(
                    [(b"River", b"Reach", b"100")],
                    dtype=[("River", "S16"), ("Reach", "S16"), ("RS", "S8")],
                )
                f.create_dataset(f"{xs.XS}/Attributes", data=attrs)
                f.create_dataset(MANNING, data=np.array([[0, 0.035]], dtype="<f4"))
                f.create_group(xs.XSEC_PROPERTIES).attrs["ICS"] = 1
        with h5py.File(self.source, "r") as f:
            self.manifest = {
                "sections": xs.section_ids(f),
                "section_count": 1,
                "connectivity": {},
                "source_inputs": {
                    "units_system": "US Customary",
                    "datasets": {name: xs.input_fingerprint(f.get(name)) for name in xs.AUTHORED},
                },
            }

    def set_roughness(self, path):
        with h5py.File(path, "r+") as f:
            f[MANNING][0, 1] = 0.05

    def test_unchanged_inputs_match(self):
        with h5py.File(self.target, "r") as f:
            xs.check_target(f, self.manifest, self.source, retain_connectivity=True)

    def test_matching_live_source_and_target_edits_cannot_reuse_stale_bundle(self):
        self.set_roughness(self.source)
        self.set_roughness(self.target)
        with h5py.File(self.target, "r") as f:
            with self.assertRaisesRegex(ValueError, "source: .*Manning's n Values.*bundle-time inputs"):
                xs.check_target(f, self.manifest, self.source, retain_connectivity=True)

    def test_target_must_match_even_without_live_source_check(self):
        self.set_roughness(self.target)
        with h5py.File(self.target, "r") as f:
            with self.assertRaisesRegex(ValueError, "target: .*Manning's n Values.*bundle-time inputs"):
                xs.check_target(f, self.manifest, None, retain_connectivity=True)

    def test_bundle_without_fingerprints_must_be_regenerated(self):
        self.manifest.pop("source_inputs")
        with h5py.File(self.target, "r") as f:
            with self.assertRaisesRegex(ValueError, "regenerate the bundle"):
                xs.check_target(f, self.manifest, self.source, retain_connectivity=True)
