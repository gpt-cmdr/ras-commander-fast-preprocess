"""Compare Composite LC cell values of ``stage2_bench --dump`` products with native geometry HDFs (D-4).

For each native HDF and each dump, prints the real cells whose ``Cells Center Manning's n``
(and, when present, every per-cell family parameter) differs bitwise, and the 4,000-cell chunk
they fall in. With ``--json`` the result is also written as a record.

Usage:
    python scripts/d4_partition/cellcmp.py --native a.hdf [b.hdf ...] --dump d1.bin [d2.bin ...] [--json out.json]
"""
from __future__ import annotations

import argparse
import json
import struct
from pathlib import Path

import h5py
import numpy as np


def read_dump(p: Path) -> dict[str, np.ndarray]:
    """Parse a ``stage2_bench`` dump: records of (ASCII tag, u64 length, length x u32).

    ``face_n``, ``cell_n`` and the ``mfn<f>`` profiles have known tags; family records
    (``<association>/<parameter>``, ``cellcls``, ``facecls``) are read up to the first
    non-printable byte, which holds for every length used here (low byte not printable ASCII).
    Only cell-length family records are kept, named as in the native HDF.
    """
    b = p.read_bytes()
    out, i = {}, 0

    def take(tag_len):
        nonlocal i
        tag = b[i:i + tag_len].decode()
        i += tag_len
        n = struct.unpack_from("<Q", b, i)[0]
        arr = np.frombuffer(b, "<u4", n, i + 8).copy()
        i += 8 + 4 * n
        return tag, arr

    for tag in ("face_n", "cell_n"):
        assert b[i:i + len(tag)] == tag.encode(), (p, i)
        out[tag] = take(len(tag))[1]
    f = 0
    while b[i:i + 3] == b"mfn" and b[i:i + len(f"mfn{f}")] == f"mfn{f}".encode():
        take(len(f"mfn{f}"))
        f += 1
    fam = None
    while i < len(b):
        j = i
        while 32 <= b[j] < 127:
            j += 1
        tag, arr = take(j - i)
        if "/" in tag:
            fam = tag.split("/")[0]
            out[tag] = arr
        elif tag == "cellcls" and fam:
            out[f"{fam}/Cell Center Classifications"] = arr
    return out


def native_cells(hdf: Path, area: str | None = None) -> tuple[str, dict[str, np.ndarray], int]:
    with h5py.File(hdf, "r") as f:
        root = f["Geometry/2D Flow Areas"]
        area = area or next(k for k in root if isinstance(root[k], h5py.Group))
        g = root[area]
        n_real = None
        cells = {"cell_n": g["Cells Center Manning's n"][()].view("<u4")}
        for fam in ("Infiltration", "Percent Impervious"):
            if fam in g:
                for key, obj in g[fam].items():
                    if isinstance(obj, h5py.Dataset) and obj.ndim == 1 and obj.dtype.kind in "fi"                             and obj.dtype.itemsize == 4:
                        cells[f"{fam}/{key}"] = obj[()].view("<u4")
        return area, cells, n_real


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--native", nargs="+", type=Path, required=True)
    ap.add_argument("--dump", nargs="*", type=Path, default=[])
    ap.add_argument("--real", type=int, help="real cell count (default: Composite LC cells = all rows checked)")
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    natives = {p: native_cells(p)[1] for p in a.native}
    record = {"native_vs_native": {}, "dump_vs_native": {}}
    ref_p = a.native[0]
    for p in a.native[1:]:
        d = np.flatnonzero(natives[ref_p]["cell_n"] != natives[p]["cell_n"])
        record["native_vs_native"][f"{ref_p.name} vs {p.name}"] = d.tolist()
        print(f"native {ref_p.name} vs {p.name}: {d.size} cells differ {d[:40].tolist()}")
    for dp in a.dump:
        dump = read_dump(dp)
        for p, nat in natives.items():
            per = {}
            for key, cn in dump.items():
                if key == "face_n" or key not in nat:
                    continue
                n = nat[key]
                m = min(cn.size, n.size) if a.real is None else min(a.real, cn.size, n.size)
                per[key] = np.flatnonzero(cn[:m] != n[:m])
            union = np.unique(np.concatenate(list(per.values()))) if per else np.array([], int)
            record["dump_vs_native"][f"{dp.name} vs {p.name}"] = {
                "datasets": sorted(per), "cells_any": union.tolist(),
                "per_dataset": {k: int(v.size) for k, v in per.items()}}
            print(f"{dp.name} vs {p.name}: {union.size} cells differ in any of {len(per)} datasets {union[:40].tolist()}")
    if a.json:
        a.json.write_text(json.dumps(record, indent=1))


if __name__ == "__main__":
    main()
