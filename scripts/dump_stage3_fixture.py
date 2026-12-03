"""Dump Stage 3 inputs/outputs from a native HEC-RAS 7.0.1 geometry HDF (read-only).

Writes raw little-endian ``<area>.<dataset>.bin`` files and ``manifest.json`` for
``crates/ras-preprocess-core/tests/native_parity.rs``.

The Manning unit constant native Stage 3 used depends on which native path computed
the tables, not on the file (see ``Units`` in ``crates/ras-preprocess-core/src/face_table.rs``):

* ``compute-property-tables``: RasProcess ``ComputePropertyTables`` (RAS Commander
  ``RasMap.recompute_property_tables``) never sets the unit system; 1.486 always.
* ``plan-compute``: tables built while writing geometry in a plan compute
  (``CompletePreprocess`` passes the project units); file units.
* ``gui``: RASMapper GUI (``LoadRasMap`` reads ``.rasmap`` ``Options/Units``); file units
  (strictly the .rasmap units, which can disagree with the geometry file).
* ``unknown``: file units (unambiguous only for US Customary geometries).

Usage::

    python scripts/dump_stage3_fixture.py <g##.hdf> <out_dir> --producer plan-compute
"""
import argparse
import hashlib
import json
import pathlib

import h5py
import numpy as np

DATASETS = [
    ("Faces Profile Info", "<i4"),
    ("Faces Profile Values", "<f4"),
    ("Faces Area Elevation Info", "<i4"),
    ("Faces Area Elevation Values", "<f4"),
    ("Faces Minimum Elevation", "<f4"),
    ("Faces Low Elevation Centroid", "<f4"),
]


def f32_bits(v) -> int:
    return int(np.float32(v).view(np.uint32))


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("src", type=pathlib.Path)
    ap.add_argument("out", type=pathlib.Path)
    ap.add_argument(
        "--producer",
        required=True,
        choices=["compute-property-tables", "plan-compute", "gui", "unknown"],
        help="native path that computed the stored face tables",
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    with h5py.File(args.src, "r") as f:
        units = f.attrs["Units System"].decode()
        if args.producer == "compute-property-tables" or units == "US Customary":
            conveyance_units = "UsCustomary"
        else:
            conveyance_units = "Si"
        manifest = {
            "source": str(args.src),
            "source_sha256": sha256(args.src),
            "file_version": f.attrs["File Version"].decode(),
            "units": units,
            "producer": args.producer,
            "conveyance_units": conveyance_units,
            "areas": [],
        }
        areas = f["Geometry/2D Flow Areas"]
        for name in areas:
            g = areas[name]
            if not isinstance(g, h5py.Group) or "Faces Profile Info" not in g:
                continue
            safe = name.replace(" ", "_")
            for ds, dt in DATASETS:
                arr = np.ascontiguousarray(g[ds][()].astype(dt))
                arr.tofile(args.out / f"{safe}.{ds.replace(' ', '_')}.bin")
            a = g.attrs
            counts = g["Faces Profile Info"][:, 1]
            manifest["areas"].append({
                "name": name,
                "file_prefix": safe,
                "faces": int(counts.shape[0]),
                "max_profile_points": int(counts.max()) if counts.size else 0,
                "faces_over_1000_points": int((counts > 1000).sum()),
                "elev_tol": float(a["Face Area Elevation Tolerance"]),
                "elev_tol_bits": f32_bits(a["Face Area Elevation Tolerance"]),
                "conveyance_ratio_tol_bits": f32_bits(a["Face Area Conveyance Ratio"]),
                "laminar_depth_bits": f32_bits(a["Laminar Depth"]),
                "mannings_n_bits": f32_bits(a["Manning's n"]),
                "multiple_face_mann_n": int(a["Multiple Face Mann n"]),
            })
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
