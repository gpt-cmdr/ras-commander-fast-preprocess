"""Freeze paired native HEC-RAS 7.0.2 geometry preprocessing runs as S2 fixtures.

Each case was preprocessed twice by RAS Commander on independent copies of a
``RasExamples`` project (``scripts/storage_s2/run_native.py``). This script
requires every geometry HDF dataset to be byte-identical between the two runs,
then copies the first run's geometry HDF and plain-text geometry to
``FIXTURE_ROOT/CASE`` with a ``native.json`` receipt (dataset shapes, dtypes and
SHA-256 of the values, plus both run receipts). It never writes into the runs.

Usage::

    python scripts/storage_s2/freeze_fixtures.py RUNS_DIR FIXTURE_ROOT CASE=RUN_PREFIX:GEOMETRY.g##.hdf ...
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

import h5py

VERSION = "HEC-RAS 7.0.2 October 2026"


def inventory(path: Path) -> dict:
    out = {}
    with h5py.File(path, "r") as f:
        version = f.attrs["File Version"]
        version = version.decode() if isinstance(version, bytes) else str(version)
        if version != VERSION:
            raise ValueError(f"{path}: {version!r} is not {VERSION!r}")

        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                buf = obj[()]
                raw = buf.tobytes() if hasattr(buf, "tobytes") else bytes(buf)
                out[name] = {"shape": list(obj.shape), "dtype": str(obj.dtype),
                             "sha256": hashlib.sha256(raw).hexdigest()}
        f.visititems(visit)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("runs", type=Path)
    ap.add_argument("root", type=Path)
    ap.add_argument("cases", nargs="+", help="CASE=RUN_PREFIX:GEOMETRY.g##.hdf")
    args = ap.parse_args()
    for spec in args.cases:
        case, rest = spec.split("=", 1)
        prefix, name = rest.split(":", 1)
        first, second = args.runs / f"{prefix}-a", args.runs / f"{prefix}-b"
        a, b = inventory(first / name), inventory(second / name)
        diff = sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k))
        if diff:
            raise SystemExit(f"{case}: native datasets differ across runs: {diff[:5]}")
        target = args.root / case
        if target.exists():
            print(f"{case}: exists, skipped")
            continue
        staging = target.with_name(case + ".staging")
        staging.mkdir(parents=True)
        shutil.copy2(first / name, staging / name)
        text = name[: -len(".hdf")]
        shutil.copy2(first / text, staging / text)
        receipts = {k: json.loads((d / "_receipt.json").read_text(encoding="utf-8")) for k, d in
                    (("a", first), ("b", second))}
        for r in receipts.values():
            r.pop("geometry_datasets", None)
        (staging / "native.json").write_text(json.dumps({
            "case": case, "geometry": name, "text_geometry": text, "file_version": VERSION,
            "runs": [str(first), str(second)], "repeat": "all datasets byte-identical",
            "datasets": a, "run_receipts": receipts,
        }, indent=1), encoding="utf-8")
        staging.rename(target)
        print(f"{case}: {len(a)} datasets, repeat identical -> {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
