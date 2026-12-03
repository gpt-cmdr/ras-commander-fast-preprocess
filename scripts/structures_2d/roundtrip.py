"""Round trip of the 2D-structure tables through the engine and the writer.

For each native 7.0.2 fixture geometry:

1. copy it and delete every ``2DBR *`` table and ``Default Weir Connectivity`` (a geometry
   before Ras.exe's weir stationing and RAS Mapper completion);
2. run ``ras-preprocess structures <stripped> --compare-to <native> --out <bundle>``;
3. write the bundle with ``write_back.py`` into a new file;
4. compare every written dataset with native: bytes, dtype, shape, maximum shape, chunks,
   compression and attributes; and check that no other dataset changed.

Usage::

    python roundtrip.py <ras-preprocess.exe> <fixtures root> <work dir> [--include-unqualified]

The fixtures root holds ``<case>/native.<geom>.hdf`` (or ``<case>/run1/native.<geom>.hdf``).
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))
from write_back import GROUP, write_back  # noqa: E402

CASES = {"bald-p05": "g03", "bald-p01": "g01", "bald-p03": "g09", "bald-p04": "g13", "bald-p18": "g11"}


def layout(ds):
    return (ds.dtype.descr, ds.shape, ds.maxshape, ds.chunks, ds.compression, ds.compression_opts,
            ds.shuffle, sorted(ds.attrs))


def inventory(path):
    out = {}
    with h5py.File(path, "r") as f:
        f.visititems(lambda k, o: out.__setitem__(k, o[()].tobytes())
                     if isinstance(o, h5py.Dataset) else None)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("exe", type=Path)
    ap.add_argument("fixtures", type=Path)
    ap.add_argument("work", type=Path)
    ap.add_argument("--include-unqualified", action="store_true")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    report = {}
    for case, geom in CASES.items():
        native = args.fixtures / case / f"native.{geom}.hdf"
        if not native.is_file():
            native = args.fixtures / case / "run1" / f"native.{geom}.hdf"
        if not native.is_file():
            report[case] = {"status": "missing"}
            continue
        stripped = args.work / f"{case}.stripped.hdf"
        bundle = args.work / f"{case}.bundle"
        written = args.work / f"{case}.written.hdf"
        for p in (stripped, written):
            p.unlink(missing_ok=True)
        shutil.rmtree(bundle, ignore_errors=True)
        shutil.copyfile(native, stripped)
        with h5py.File(stripped, "r+") as f:
            removed = [k for k in f[GROUP]
                       if k.startswith("2DBR") or k == "Default Weir Connectivity"]
            for k in removed:
                del f[GROUP][k]
        cmd = [str(args.exe), "structures", str(stripped), "--compare-to", str(native), "--out", str(bundle)]
        if args.include_unqualified:
            cmd.append("--include-unqualified")
        run = subprocess.run(cmd, capture_output=True, text=True)
        if run.returncode != 0:
            report[case] = {"status": "no_bundle", "stderr": run.stderr.strip()[-300:]}
            continue
        names = write_back(bundle, written, args.include_unqualified)
        rows = {}
        with h5py.File(native, "r") as n, h5py.File(written, "r") as w:
            for name in names:
                path = f"{GROUP}/{name}"
                if path not in n:
                    rows[name] = {"identical": path not in w, "native": "absent"}
                    continue
                same = (path in w and layout(n[path]) == layout(w[path])
                        and n[path][()].tobytes() == w[path][()].tobytes())
                rows[name] = {"identical": bool(same)}
        before, after = inventory(stripped), inventory(written)
        untouched = all(after.get(k) == v for k, v in before.items())
        report[case] = {"removed": removed, "written": rows, "other_datasets_unchanged": untouched}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
