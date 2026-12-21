"""Fixture-free checks for cross-section write-back validation."""
import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np

from scripts import hdf_writeback as mixed
from scripts.structures_2d import write_back as structures
from scripts.xs_tables import write_back as xs


MANNING = f"{xs.XS}/Manning's n Values"


class ValidateTablesTest(unittest.TestCase):
    def test_nonfinite_values_require_matching_native_surface_area_overflow(self):
        name = f"{xs.PROPERTY_TABLES}/Cell Value"
        info_name = f"{xs.PROPERTY_TABLES}/Cell Info"
        native = np.array([[0, 0, 1], [1, 1, np.inf]], dtype="<f4")
        cell_info = np.array([[0, 2]], dtype="<i4")
        with h5py.File("reach-cell-validation.h5", "w", driver="core", backing_store=False) as target:
            target[name] = native
            target[info_name] = cell_info
            xs._check_finite_table(name, native.copy(), target, cell_info)
            # Non-terminal row +inf is refused even when present in target bytes.
            non_terminal = np.array([[0, 0, np.inf], [1, 1, 2]], dtype="<f4")
            target[name][...] = non_terminal
            with self.assertRaisesRegex(ValueError, "non-finite values"):
                xs._check_finite_table(name, non_terminal.copy(), target, cell_info)
            target[name][...] = native
            # build-hdf provenance marker refuses stale terminal +inf.
            target.attrs[xs.PRODUCER_ATTRIBUTE] = "ras-preprocess build-hdf"
            with self.assertRaisesRegex(ValueError, "non-finite values"):
                xs._check_finite_table(name, native.copy(), target, cell_info)
            del target.attrs[xs.PRODUCER_ATTRIBUTE]
            for row, column, value in ((0, 2, np.inf), (1, 0, np.inf), (1, 1, np.inf),
                                       (1, 2, -np.inf), (1, 2, np.nan)):
                with self.subTest(row=row, column=column, value=value):
                    candidate = native.copy()
                    candidate[row, column] = value
                    with self.assertRaisesRegex(ValueError, "non-finite values"):
                        xs._check_finite_table(name, candidate, target, cell_info)
            del target[info_name]
            with self.assertRaisesRegex(ValueError, "non-finite values"):
                xs._check_finite_table(name, native, target)
            target[info_name] = cell_info
            del target[name]
            with self.assertRaisesRegex(ValueError, "non-finite values"):
                xs._check_finite_table(name, native, target)

    def test_flow_distribution_has_its_own_packed_elevation_grid(self):
        manifest = {"section_count": 1, "slice_width": 1}
        tables = {
            f"{xs.PROPERTY_TABLES}/XSEC Info": np.array([[0, 1, 0]], dtype="<i4"),
            f"{xs.PROPERTY_TABLES}/XSEC Value": np.zeros((1, 23), dtype="<f4"),
            f"{xs.FLOW}/Info": np.array([[0, 2, 1]], dtype="<i4"),
            f"{xs.FLOW}/Water Surface": np.zeros((3, 3), dtype="<f4"),
        }
        tables.update({f"{xs.FLOW}/{name}": np.zeros((3, 1), dtype="<f4") for name in xs.SLICES})
        with h5py.File("flow-grid-validation.h5", "w", driver="core", backing_store=False) as target:
            xs.validate(manifest, tables, target)
            tables[f"{xs.FLOW}/Info"][0, 1] = 3
            with self.assertRaisesRegex(ValueError, "Info does not cover Value"):
                xs.validate(manifest, tables, target)
            tables[f"{xs.FLOW}/Info"][0, 1] = 2
            tables[f"{xs.FLOW}/Water Surface"][-1, 0] = 1
            with self.assertRaisesRegex(ValueError, "invalid padding row"):
                xs.validate(manifest, tables, target)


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

    def write_bundle(self):
        bundle = self.target.parent / "bundle" / "1d"
        bundle.mkdir(parents=True)
        manifest = {
            **self.manifest,
            "kind": "ras-preprocess 1D cross-section tables",
            "file_version": xs.FILE_VERSION,
            "geometry_hdf": str(self.source),
            "power_body": "l9",
            "slice_width": 1,
            "junctions": [],
            "datasets": [],
        }
        for i, (name, (dtype, cols)) in enumerate(xs.expected_inventory(manifest).items()):
            if name.endswith("XSEC Info"):
                array = np.array([[0, 1, 0]], dtype=dtype)
            elif name.endswith("Cell Info"):
                array = np.array([[0, 1]], dtype=dtype)
            elif name == f"{xs.FLOW}/Info":
                array = np.array([[0, 1, 1]], dtype=dtype)
            elif name.startswith(xs.FLOW + "/") and not name.endswith("/Stations"):
                array = np.zeros((2, cols), dtype=dtype)
            else:
                array = np.zeros((1, cols) if cols else (1,), dtype=dtype)
            filename = f"table-{i}.bin"
            (bundle / filename).write_bytes(array.tobytes())
            manifest["datasets"].append(
                {"dataset": name, "dtype": dtype, "shape": list(array.shape), "file": filename}
            )
        group = f"{xs.GEOM_PREPROCESS}/NODE2ICS"
        name = f"{group}/NODE2ICS"
        (bundle / "nodes.bin").write_bytes(np.array([1], dtype="<i4").tobytes())
        manifest["connectivity"] = {
            "groups": [group],
            "datasets": [{"dataset": name, "dtype": "<i4", "shape": [1], "file": "nodes.bin"}],
            "group_attributes": [],
        }
        (bundle / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        return bundle, manifest

    def test_replay_sub_bundle_refuses_before_opening_target(self):
        bundle, manifest = self.write_bundle()
        manifest["qualification_replay"] = True
        (bundle / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        original = self.target.read_bytes()
        output = self.target.parent / "output.hdf"
        with patch.object(xs.h5py, "File") as open_hdf:
            with self.assertRaisesRegex(ValueError, "qualification replay is comparison-only"):
                xs.write_back(self.target, bundle, output)
            open_hdf.assert_not_called()
        self.assertFalse(output.exists())
        self.assertEqual(self.target.read_bytes(), original)

    def test_build_hdf_producer_target_is_refused(self):
        bundle, _ = self.write_bundle()
        with h5py.File(self.target, "r+") as f:
            f.attrs[xs.PRODUCER_ATTRIBUTE] = "ras-preprocess build-hdf"
        output = self.target.parent / "refused.hdf"
        with self.assertRaisesRegex(ValueError, xs.PRODUCER_ATTRIBUTE):
            xs.write_back(self.target, bundle, output)
        self.assertFalse(output.exists())

    def test_ordinary_sub_bundle_writes_tables_and_connectivity(self):
        bundle, manifest = self.write_bundle()
        output = self.target.parent / "output.hdf"
        original = self.target.read_bytes()
        receipt = xs.write_back(self.target, bundle, output)
        node = manifest["connectivity"]["datasets"][0]["dataset"]
        self.assertIn(node, receipt["datasets_written"])
        self.assertIn(f"{xs.PROPERTY_TABLES}/XSEC Info", receipt["datasets_written"])
        with h5py.File(output, "r") as f:
            np.testing.assert_array_equal(f[node][()], [1])
            np.testing.assert_array_equal(f[f"{xs.PROPERTY_TABLES}/XSEC Info"][()], [[0, 1, 0]])
        self.assertEqual(self.target.read_bytes(), original)

    def write_mixed_bundle(self, group, structure_arrays):
        xs_bundle, xs_manifest = self.write_bundle()
        bundle = xs_bundle.parent
        structure_bundle = bundle / "structures"
        structure_bundle.mkdir()
        (bundle / "manifest.json").write_text(json.dumps({
            "geometry_hdf": str(self.source),
            "areas": [{"area": "AREA", "attributes": {}}],
            "datasets": [],
            "one_d": {"bundle": xs_bundle.name},
            "structure_bundle": structure_bundle.name,
        }), encoding="utf-8")
        entries = []
        for i, (name, values) in enumerate(structure_arrays.items()):
            filename = f"structure-{i}.bin"
            (structure_bundle / filename).write_bytes(values.tobytes())
            entries.append({
                "name": name, "dtype": values.dtype.descr, "shape": values.shape,
                "file": filename, "qualified": True,
            })
        (structure_bundle / "manifest.json").write_text(json.dumps({
            "geometry": str(self.source), "group": group, "datasets": entries,
        }), encoding="utf-8")

        groups = [f"{xs.GEOM_PREPROCESS}/{name}" for name in xs.RETAINED_GROUPS]
        xs_manifest["connectivity"]["groups"] = groups
        (xs_bundle / "manifest.json").write_text(json.dumps(xs_manifest), encoding="utf-8")
        _, xs_arrays = xs.load_bundle(xs_bundle)
        _, connectivity = xs.load_connectivity(xs_bundle, xs_manifest)
        with h5py.File(self.target, "r+") as f:
            area = f.create_group("Geometry/2D Flow Areas/AREA")
            area["Cells Face and Orientation Info"] = [[0, 0]]
            area["Faces FacePoint Indexes"] = [[0, 1]]
            f["Geometry"].attrs["Complete Geometry"] = "True"
            for path in groups:
                f.create_group(path)
            for path, values in (xs_arrays | connectivity).items():
                f[path] = values
            for name, values in structure_arrays.items():
                f[f"{group}/{name}"] = values
        return bundle

    def test_mixed_write_back_accepts_default_weir_bundle(self):
        weir = np.array(
            [(0, b"HW", b"1", 1.25)],
            dtype=[("SID", "<i4"), ("HW/TW", "S2"), ("RS/FP", "S10"), ("Station", "<f4")],
        )
        bundle = self.write_mixed_bundle(structures.GROUP, {"Default Weir Connectivity": weir})
        before = self.target.read_bytes()
        receipt = mixed.write_back(self.target, bundle)
        self.assertIn(mixed.WEIR_CONNECTIVITY, receipt["one_d"]["connectivity_verified"])
        self.assertEqual(receipt["untouched_datasets_changed"], [])
        self.assertEqual(Path(receipt["backup"]).read_bytes(), before)
        with h5py.File(self.target, "r") as f:
            self.assertEqual(f[mixed.WEIR_CONNECTIVITY][()].tobytes(), weir.tobytes())

    def test_mixed_write_back_refuses_barrel_cells_before_writing(self):
        cells = np.array([(0, 0, 0, 1, 0.0, 1.25)], dtype=structures.BARREL_DTYPE)
        bundle = self.write_mixed_bundle(
            structures.BARREL_GROUP, {"Upstream Cells": cells, "Downstream Cells": cells},
        )
        before = self.target.read_bytes()
        paths_before = set(self.target.parent.iterdir())
        with self.assertRaisesRegex(mixed.ValidationError, "requires a structure bundle for Geometry/Structures"):
            mixed.write_back(self.target, bundle)
        self.assertEqual(self.target.read_bytes(), before)
        self.assertEqual(set(self.target.parent.iterdir()), paths_before)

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

    def write_bridge_bundle(self):
        bundle, manifest = self.write_bundle()
        plan = self.target.with_suffix(".p01")
        plan.write_bytes(b"Unsteady Bridges Friction Slope Method=1\n")
        row = np.array(
            [(b"Bridge", b"R, A (100)", b"17Dec2002 15:45:09", 2)],
            dtype=[("Type", "S16"), ("Groupname", "S45"), ("Last Edited", "S18"), ("SNN ID", "<i4")],
        )
        for path in (self.source, self.target):
            with h5py.File(path, "r+") as f:
                f.create_dataset(xs.STRUCTURE_ATTRIBUTES, data=row)
                manifest["source_inputs"]["datasets"].update(
                    {name: xs.input_fingerprint(f.get(name)) for name in (*xs.BRIDGE_AUTHORED, xs.STRUCTURE_ATTRIBUTES)}
                )
        bridge = {
            "structure": "R, A (100)",
            "plan": {"path": str(plan), "sha256": hashlib.sha256(plan.read_bytes()).hexdigest()},
            "internal_boundary": 1,
            "solver_station": 2,
        }
        group = f"{xs.GEOM_PREPROCESS}/IBC_CON"
        node2ics = f"{xs.GEOM_PREPROCESS}/NODE2ICS"
        manifest["connectivity"]["groups"].extend([group, node2ics])
        for leaf, word in (("IBCIX", 1), ("N2IBC", 2)):
            filename = f"{leaf}.bin"
            (bundle / filename).write_bytes(np.array([word], dtype="<i4").tobytes())
            manifest["connectivity"]["datasets"].append(
                {"dataset": f"{group}/{leaf}", "dtype": "<i4", "shape": [1], "file": filename}
            )
        for leaf, arr in (("NODE2NRC", [0, 1]), ("NODE2IBC", [0, 1])):
            filename = f"{leaf}.bin"
            (bundle / filename).write_bytes(np.array(arr, dtype="<i4").tobytes())
            manifest["connectivity"]["datasets"].append(
                {"dataset": f"{node2ics}/{leaf}", "dtype": "<i4", "shape": [len(arr)], "file": filename}
            )
        for leaf, array in (
            ("info", np.array([[0, 2], [2, 2]], dtype="<i4")),
            ("values", np.array([[0, 10], [5, 11], [0, 11], [5, 12]], dtype="<f4")),
        ):
            filename = f"bridge-{leaf}.bin"
            (bundle / filename).write_bytes(array.tobytes())
            bridge[leaf] = {"file": filename, "dtype": array.dtype.str, "shape": array.shape}
        manifest["bridge"] = bridge
        (bundle / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        return bundle, plan

    def test_unchanged_qualified_plan_permits_bridge_write_back(self):
        bundle, _ = self.write_bridge_bundle()
        output = self.target.with_name("output.hdf")
        xs.write_back(self.target, bundle, output)
        with h5py.File(output, "r") as f:
            np.testing.assert_array_equal(f[f"{xs.STRUCTURE_TABLES}/R, A (100)/Info"][:],
                                          [[0, 2], [2, 2]])

    def test_changed_qualified_plan_refuses_before_opening_target(self):
        bundle, plan = self.write_bridge_bundle()
        plan.write_bytes(b"Unsteady Bridges Friction Slope Method=2\n")
        output = self.target.with_name("output.hdf")
        with patch.object(xs.h5py, "File") as open_hdf:
            with self.assertRaisesRegex(ValueError, "qualified bridge plan differs"):
                xs.write_back(self.target, bundle, output, check_source=False)
            open_hdf.assert_not_called()
        self.assertFalse(output.exists())

    def test_bridge_family_can_be_created_without_a_native_table(self):
        with h5py.File(self.target, "r+") as f:
            row = np.array(
                [(b"Bridge", b"R, A (100)", b"17Dec2002 15:45:09", 2)],
                dtype=[("Type", "S16"), ("Groupname", "S45"), ("Last Edited", "S18"), ("SNN ID", "<i4")],
            )
            f.create_dataset(xs.STRUCTURE_ATTRIBUTES, data=row)
            self.assertNotIn(xs.STRUCTURE_TABLES, f)
            spec = {"structure": "R, A (100)", "internal_boundary": 1, "solver_station": 2}
            info = np.array([[0, 2], [2, 2]], dtype="<i4")
            values = np.array([[0, 10], [5, 11], [0, 11], [5, 12]], dtype="<f4")
            xs.write_bridges(f, self.manifest, [(spec, info, values)])
            ratings = f[xs.STRUCTURE_TABLES]
            family = ratings["R, A (100)"]
            np.testing.assert_array_equal(family["Values"][:], values)
            np.testing.assert_array_equal(family["Info"][:], info)
            self.assertEqual(ratings.attrs["NRCF"], 1)
            self.assertEqual(family.attrs["SSN ID"], 2)
            self.assertEqual(family.attrs["Edited Date/Time"], b"17Dec2002 15:45:09")

    def test_bundle_without_fingerprints_must_be_regenerated(self):
        self.manifest.pop("source_inputs")
        with h5py.File(self.target, "r") as f:
            with self.assertRaisesRegex(ValueError, "regenerate the bundle"):
                xs.check_target(f, self.manifest, self.source, retain_connectivity=True)

    def test_ungaged_stripped_target_reconstructs_and_conflicting_target_refuses(self):
        node_path = f"{xs.GEOM_PREPROCESS}/Node Info/Node Attributes"
        dtype = [
            ("River", "S16"), ("Reach", "S16"), ("Station", "S8"),
            ("Name", "S16"), ("Type", "S16"), ("Snet Type", "<i4"),
        ]
        expected_nodes = np.array(
            [(b"River", b"Reach", b"100", b"", b"XS", 1),
             (b"River", b"Reach", b"99.99999", b"", b"Ungaged", 10)],
            dtype=dtype,
        )
        other_nodes = np.array(
            [(b"River", b"Reach", b"100", b"", b"XS", 1),
             (b"River", b"Reach", b"50.00000", b"", b"Ungaged", 10)],
            dtype=dtype,
        )
        self.manifest["section_count"] = 2
        with h5py.File(self.source, "r+") as f:
            f[xs.XSEC_PROPERTIES].attrs["ICS"] = 2
            f.create_dataset(node_path, data=expected_nodes)
        with h5py.File(self.target, "r+") as f:
            del f[xs.XSEC_PROPERTIES].attrs["ICS"]

        conn = {node_path: expected_nodes}
        # Stripped target (no Node Info) is accepted for reconstruction from bundle connectivity.
        with h5py.File(self.target, "r") as f:
            checks = xs.check_target(f, self.manifest, self.source, conn, retain_connectivity=False)
            self.assertIn(
                "stripped target auxiliary cross-section layout will be reconstructed from bundle",
                checks,
            )
            # Retaining connectivity on a stripped target must still fail closed.
            with self.assertRaisesRegex(ValueError, "lacks native auxiliary cross-section connectivity"):
                xs.check_target(f, self.manifest, self.source, conn, retain_connectivity=True)

        # Conflicting existing auxiliary layout on target must still refuse.
        with h5py.File(self.target, "r+") as f:
            f[xs.XSEC_PROPERTIES].attrs["ICS"] = 2
            f.create_dataset(node_path, data=other_nodes)
        with h5py.File(self.target, "r") as f:
            with self.assertRaisesRegex(ValueError, "native auxiliary cross-section layout differs"):
                xs.check_target(f, self.manifest, self.source, conn, retain_connectivity=False)

    def test_multiple_storage_ratings_with_inline_structures(self):
        self.manifest["inline_count"] = 1
        self.manifest["slice_width"] = 3
        self.manifest["junctions"] = []
        self.manifest["storage_ratings"] = [
            {"name": "2074", "edited": "21Nov2011 08:58:18", "structure_node": 28, "curve_number": 1},
            {"name": "2076", "edited": "21Nov2011 08:59:11", "structure_node": 29, "curve_number": 2},
        ]
        entries = xs.storage_rating_entries(self.manifest)
        self.assertEqual([g for g, _ in entries], [
            f"{xs.STRUCTURE_TABLES}/2074",
            f"{xs.STRUCTURE_TABLES}/2076",
        ])
        inv = xs.expected_inventory(self.manifest)
        self.assertIn(f"{xs.STRUCTURE_TABLES}/2074/Info", inv)
        self.assertIn(f"{xs.STRUCTURE_TABLES}/2076/Values", inv)

        # Duplicate family names are rejected.
        bad = dict(self.manifest)
        bad["storage_ratings"] = [
            {"name": "2074", "edited": "21Nov2011 08:58:18", "structure_node": 28, "curve_number": 1},
            {"name": "2074", "edited": "21Nov2011 08:59:11", "structure_node": 29, "curve_number": 2},
        ]
        with self.assertRaisesRegex(ValueError, "duplicate storage rating family"):
            xs.storage_rating_entries(bad)

    def test_plural_only_bridges_manifest_checks_bridge_fingerprints(self):
        bundle, _ = self.write_bridge_bundle()
        manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
        bridge = manifest.pop("bridge")
        second = dict(bridge, structure="R, A (200)", internal_boundary=2, solver_station=4)
        manifest["bridges"] = [bridge, second]

        # Plural-only two-bridge manifest passes when bridge fingerprints match.
        with h5py.File(self.target, "r") as f:
            xs.check_source_inputs(f, manifest, "target")

        # Tampering with a bridge-specific fingerprint still refuses.
        tampered = json.loads(json.dumps(manifest))
        bridge_key = xs.BRIDGE_AUTHORED[0]
        tampered["source_inputs"]["datasets"][bridge_key] = {"sha256": "0" * 64}
        with h5py.File(self.target, "r") as f:
            with self.assertRaisesRegex(ValueError, "differs from the bundle-time inputs"):
                xs.check_source_inputs(f, tampered, "target")
