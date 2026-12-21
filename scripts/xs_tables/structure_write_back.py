"""Write a ras-preprocess culvert structure-table bundle into a new HEC-RAS 7.0.2 HDF.

The bundle comes from ``ras-preprocess culvert-htab GEOMETRY.g##.hdf --generate
--out DIR``: ``manifest.json`` plus one raw little-endian ``Info`` (int32) and
``Values`` (float32) file per structure. Production bundles come from the
``culverts`` directory of ``ras-preprocess all --out``. Diagnostic bundles
contain complete families that matched a native reference.

This is the D1 write-back path (``write_back.py``) for structure tables. It

1. checks the target: root ``File Version`` ``HEC-RAS 7.0.2 October 2026``,
   that every bundle structure has authored culvert attributes, and that the
   authored structure inputs (``Geometry/Structures`` attributes, culvert
   groups, profiles, table info) equal the bundle source byte for byte;
2. validates the bundle: dtypes, shapes, packed ``Info`` offsets and counts,
   finite values;
3. copies the target to a temporary sibling and creates or replaces each
   structure's ``Info`` and ``Values`` with the native 7.0.2 layout
   (contiguous, fill value zero, no attributes), sets the preprocessor's
   group attributes (``Free Flow points``, ``Number Curves``, ``Total number
   points``, ``Max number Submerged points``) and the root
   ``ras-commander Corrections`` attribute when corrections were applied;
4. reads every written dataset back, checks that no other dataset changed,
   then publishes with an exclusive create and writes a receipt.

Usage::

    python scripts/xs_tables/structure_write_back.py TARGET.hdf BUNDLE_DIR OUTPUT.hdf [--receipt R.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from write_back import CORRECTIONS_ATTRIBUTE, FILE_VERSION, dataset_hashes  # noqa: E402

KIND = "ras-preprocess culvert structure tables"
STRUCTURES = "Geometry/Structures"
TABLES = f"{STRUCTURES}/Property Tables"
AUTHORED = (
    f"{STRUCTURES}/Attributes", f"{STRUCTURES}/Culvert Groups/Attributes",
    f"{STRUCTURES}/Table Info", f"{STRUCTURES}/Profile Data",
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def load_bundle(bundle: Path):
    manifest = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    _check(manifest.get("kind") == KIND, f"not a {KIND!r} bundle")
    structures = {}
    for s in manifest["structures"]:
        info = np.fromfile(bundle / s["info"]["file"], dtype="<i4").reshape(s["info"]["shape"])
        values = np.fromfile(bundle / s["values"]["file"], dtype="<f4").reshape(s["values"]["shape"])
        structures[s["structure"]] = (info, values, s)
    return manifest, structures


def validate(structures) -> list[str]:
    for name, (info, values, _) in structures.items():
        _check(info.ndim == 2 and info.shape[1] == 2 and values.ndim == 2 and values.shape[1] == 2,
               f"{name}: bad shapes")
        _check(np.isfinite(values).all(), f"{name}: non-finite values")
        expected = 0
        for start, count in info:
            _check(start == expected and count > 0, f"{name}: Info is not packed")
            expected += count
        _check(expected == len(values), f"{name}: Info counts do not cover Values")
    return ["dtypes and shapes", "packed Info offsets and counts", "finite values"]


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_authored_inputs(manifest: dict) -> list[str]:
    authored = manifest.get("authored_inputs")
    if authored is None:
        return []
    _check(isinstance(authored, dict), "manifest authored_inputs must be an object")
    for path_key, hash_key in (("plan", "plan_sha256"), ("text_geometry", "text_geometry_sha256")):
        raw_path = authored.get(path_key)
        expected = authored.get(hash_key)
        _check(
            isinstance(raw_path, str) and bool(raw_path) and isinstance(expected, str) and bool(expected),
            f"manifest authored_inputs missing {path_key}/{hash_key}",
        )
        file_path = Path(raw_path)
        _check(file_path.is_file(), f"authored culvert input missing: {file_path}")
        actual = _file_sha256(file_path)
        _check(
            actual == expected.lower(),
            f"authored culvert input changed after bundle capture ({path_key}): {file_path}",
        )
    return ["authored plan and text geometry match captured hashes"]


def check_target(f: h5py.File, structures, source: Path | None) -> list[str]:
    fv = f.attrs.get("File Version", b"")
    fv = fv.decode() if isinstance(fv, bytes) else str(fv)
    _check(fv == FILE_VERSION, f"root File Version {fv!r} != {FILE_VERSION!r}")
    types = {r["Groupname"].decode().strip(): r["Type"].decode().strip()
             for r in f[f"{STRUCTURES}/Attributes"][()]}
    for name in structures:
        _check("/" not in name and types.get(name) == "Culvert", f"{name}: not an authored culvert")
    checks = ["file version", "authored culvert structures present"]
    if source is not None:
        with h5py.File(source, "r") as s:
            for name in AUTHORED:
                a, b = s.get(name), f.get(name)
                _check((a is None) == (b is None), f"{name}: present in only one of source and target")
                if a is not None:
                    _check(a.dtype == b.dtype and a.shape == b.shape and a[()].tobytes() == b[()].tobytes(),
                           f"{name}: the target's authored input differs from the bundle source")
        checks.append("authored structure inputs equal the bundle source byte for byte")
    return checks


def properties(d: h5py.Dataset) -> dict:
    plist = d.id.get_create_plist()
    return {"dtype": str(d.dtype), "shape": d.shape, "maxshape": d.maxshape, "chunks": d.chunks,
            "compression": d.compression, "layout": plist.get_layout(),
            "fillvalue": repr(d.fillvalue), "attrs": sorted(d.attrs)}


def write(f: h5py.File, manifest: dict, structures) -> None:
    if not structures:
        return
    families = f.require_group(TABLES)
    absent = set(structures) - set(families.keys())
    if absent:
        node2nrc = f.get("Geometry/GeomPreprocess/NODE2ICS/NODE2NRC")
        authored = {r["Groupname"].decode().strip(): r for r in f[f"{STRUCTURES}/Attributes"][()]}
        for name in sorted(absent):
            row = authored[name]
            snn = int(row["SNN ID"])
            if node2nrc is not None:
                _check(1 <= snn <= len(node2nrc) and int(node2nrc[snn - 1]) > 0,
                       f"{name}: missing NODE2NRC rating-family index for SNN ID {snn}")
                ib_curve_num = int(node2nrc[snn - 1])
            else:
                _check(len(structures) == 1 and not len(families),
                       "creating a rating table without NODE2NRC requires one culvert and no other families")
                ib_curve_num = 1
            g = families.create_group(name)
            g.attrs.create("Edited Date/Time", row["Last Edited"], dtype=row.dtype["Last Edited"])
            g.attrs.create("Encroachment", np.bytes_("False"))
            g.attrs.create("IB Curve Number", np.int32(ib_curve_num))
            g.attrs.create("SSN ID", np.int32(snn))
        families.attrs["NRCF"] = np.int32(len(families))
    for name, (info, values, spec) in structures.items():
        g = families[name]
        for leaf, a in (("Info", info.astype("<i4")), ("Values", values.astype("<f4"))):
            if leaf in g:
                del g[leaf]
            g.create_dataset(leaf, data=a)
        for attr, value in (("Free Flow points", info[0][1]), ("Number Curves", len(info)),
                            ("Total number points", len(values)),
                            ("Max number Submerged points", spec["max_submerged_points"])):
            g.attrs.modify(attr, np.int32(value))
    if manifest.get("corrections"):
        f.attrs[CORRECTIONS_ATTRIBUTE] = np.bytes_(";".join(c["id"] for c in manifest["corrections"]))


def write_back(target: Path, bundle: Path, output: Path, check_source: bool = True) -> dict:
    manifest, structures = load_bundle(bundle)
    if output.exists():
        raise FileExistsError(output)
    source = Path(manifest["geometry_hdf"]) if check_source else None
    rec: dict = {"target": str(target), "bundle": str(bundle), "output": str(output),
                 "source": str(source) if source else None,
                 "structures": sorted(structures),
                 "corrections": [c["id"] for c in manifest.get("corrections") or []]}
    authored_checks = check_authored_inputs(manifest) if check_source else []
    with h5py.File(target, "r") as f:
        rec["target_checks"] = check_target(f, structures, source) + authored_checks
        native_props = {f"{name}/{leaf}": properties(f[f"{TABLES}/{name}/{leaf}"])
                        for name in structures for leaf in ("Info", "Values")
                        if f"{TABLES}/{name}/{leaf}" in f}
        native_attrs = {name: {k: repr(v) for k, v in f[f"{TABLES}/{name}"].attrs.items()}
                        for name in structures if f"{TABLES}/{name}" in f}
    rec["validation"] = validate(structures)
    before = dataset_hashes(target)
    fd, tmp = tempfile.mkstemp(prefix=output.name + ".", suffix=".tmp", dir=output.parent)
    os.close(fd)
    tmp = Path(tmp)
    written = [f"{TABLES}/{n}/{leaf}" for n in structures for leaf in ("Info", "Values")]
    try:
        shutil.copyfile(target, tmp)
        with h5py.File(tmp, "r+") as f:
            write(f, manifest, structures)
        written_props = {}
        with h5py.File(tmp, "r") as f:
            for name, (info, values, _) in structures.items():
                for leaf, a in (("Info", info), ("Values", values)):
                    d = f[f"{TABLES}/{name}/{leaf}"]
                    if d.shape != a.shape or d[()].tobytes() != a.astype(d.dtype).tobytes():
                        raise RuntimeError(f"{name}/{leaf} failed exact readback")
                    if d.dtype != a.dtype or d.chunks is not None or d.attrs:
                        raise RuntimeError(f"{name}/{leaf}: invalid culvert dataset layout")
                    written_props[f"{name}/{leaf}"] = properties(d)
            rec["group_attributes_equal_target"] = len(native_attrs) == len(structures) and all(
                {k: repr(v) for k, v in f[f"{TABLES}/{n}"].attrs.items()} == attrs
                for n, attrs in native_attrs.items())
            rec["root_corrections_attribute"] = (f.attrs[CORRECTIONS_ATTRIBUTE].decode()
                                                 if CORRECTIONS_ATTRIBUTE in f.attrs else None)
        after = dataset_hashes(tmp)
        changed = sorted(k for k in before.keys() | after.keys() if before.get(k) != after.get(k))
        outside = [k for k in changed if k not in written]
        if outside:
            raise RuntimeError(f"datasets outside the bundle changed: {outside[:5]}")
        with open(output, "xb") as out, open(tmp, "rb") as src:
            shutil.copyfileobj(src, out, 1 << 20)
    finally:
        tmp.unlink(missing_ok=True)
    rec["datasets_written"] = written
    rec["datasets_changed_values"] = changed
    rec["datasets_tracked"] = len(after)
    rec["layout_equal_target"] = written_props == native_props
    rec["output_sha256"] = _file_sha256(output)
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("target", type=Path, help="geometry or plan HDF, opened read-only")
    ap.add_argument("bundle", type=Path)
    ap.add_argument("output", type=Path, help="new HDF to create (must not exist)")
    ap.add_argument("--receipt", type=Path)
    ap.add_argument("--no-source-check", action="store_true")
    args = ap.parse_args()
    rec = write_back(args.target, args.bundle, args.output, check_source=not args.no_source_check)
    text = json.dumps(rec, indent=2)
    if args.receipt:
        args.receipt.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    sys.exit(main())
