"""Compare every 1D cross-section dataset of a written HDF with native HEC-RAS 7.0.2.

For each dataset under ``Geometry/Cross Sections/Property Tables``,
the compiled connectivity groups (``IBC_CON``, ``NODE2ICS``, ``Node Info``,
``Reach Connections``, ``Skyline``, ``Storage Areas`` under
``Geometry/GeomPreprocess``), ``Geometry/Storage Areas/Polygon Area``,
``Geometry/Cross Sections/Flow Distribution`` and
``Geometry/GeomPreprocess/XSEC Properties`` it compares the dtype, shape,
maximum shape, chunks, filters and their parameters, fill value, allocation
and fill times, the attribute names in order with their HDF types (class,
size, string padding, character set), shapes and raw bytes, and the value
bytes. Group attributes and member lists are compared too. Exits nonzero on
any difference.

Usage::

    python scripts/xs_tables/verify_layout.py WRITTEN.hdf NATIVE.hdf [--json OUT.json]
    python scripts/xs_tables/verify_layout.py --strip SOURCE.hdf STRIPPED.hdf

``--strip`` writes a copy of SOURCE without those datasets and groups (and
without the ``ICS`` attribute), to prove the writer creates them from its rules.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

GROUPS = ("Geometry/Cross Sections/Property Tables",
          "Geometry/Cross Sections/Flow Distribution",
          "Geometry/GeomPreprocess/XSEC Properties")
# Compiled connectivity and storage-area products (workstream S2), replaced whole.
CONNECTIVITY = tuple(f"Geometry/GeomPreprocess/{g}" for g in
                     ("IBC_CON", "NODE2ICS", "Node Info", "Reach Connections", "Skyline", "Storage Areas"))
STORAGE = "Geometry/Storage Areas"
POLYGON_AREA = f"{STORAGE}/Polygon Area"


def attr_info(obj) -> list:
    out = []
    for name in obj.attrs:
        a = obj.attrs.get_id(name)
        t = a.get_type()
        s = a.get_space()
        raw = np.empty(s.shape if s.get_simple_extent_type() == h5py.h5s.SIMPLE else (), dtype=f"V{t.get_size()}")
        a.read(raw, mtype=t)
        info = {"name": name, "class": t.get_class(), "size": t.get_size(),
                "shape": list(s.shape) if s.get_simple_extent_type() == h5py.h5s.SIMPLE else None,
                "bytes": raw.tobytes().hex()}
        if t.get_class() == h5py.h5t.STRING:
            info.update(strpad=t.get_strpad(), cset=t.get_cset())
        out.append(info)
    return out


def type_info(t) -> list:
    """Class, size and string padding of a type, with compound members in order."""
    info = [t.get_class(), t.get_size()]
    if t.get_class() == h5py.h5t.STRING:
        info += [t.get_strpad(), t.get_cset()]
    if t.get_class() == h5py.h5t.COMPOUND:
        info += [[t.get_member_name(i).decode(), t.get_member_offset(i), type_info(t.get_member_type(i))]
                 for i in range(t.get_nmembers())]
    return info


def stored_bytes(d: h5py.Dataset) -> bytes:
    """The values read with the file type itself, so string padding is kept."""
    buf = np.empty(d.shape, dtype=d.dtype)
    if d.size:
        d.id.read(h5py.h5s.ALL, h5py.h5s.ALL, buf, mtype=d.id.get_type())
    return buf.tobytes()


def dataset_info(d: h5py.Dataset) -> dict:
    p = d.id.get_create_plist()
    filters = [[p.get_filter(i)[0], list(p.get_filter(i)[2])] for i in range(p.get_nfilters())]
    return {"dtype": d.dtype.str, "shape": list(d.shape), "maxshape": list(d.maxshape),
            "chunks": list(d.chunks) if d.chunks else None, "filters": filters,
            "fill": np.asarray(d.fillvalue).tobytes().hex(), "alloc_time": p.get_alloc_time(),
            "fill_time": p.get_fill_time(), "layout": p.get_layout(), "attrs": attr_info(d),
            "type": type_info(d.id.get_type()), "values": stored_bytes(d)}


def compare(written: Path, native: Path) -> dict:
    report = {"written": str(written), "native": str(native), "groups": {}, "datasets": {}, "differences": []}
    with h5py.File(written, "r") as w, h5py.File(native, "r") as n:
        for group in GROUPS + CONNECTIVITY + ((STORAGE,) if POLYGON_AREA in n else ()):
            if group not in n:
                if group in w:
                    report["differences"].append(f"{group}: present only in the written file")
                continue
            if group not in w:
                report["differences"].append(f"{group}: missing")
                continue
            gw, gn = w[group], n[group]
            if group != STORAGE and list(gw.keys()) != list(gn.keys()):
                report["differences"].append(f"{group}: members {list(gw.keys())} != {list(gn.keys())}")
            if group != STORAGE and attr_info(gw) != attr_info(gn):
                report["differences"].append(f"{group}: group attributes differ")
            report["groups"][group] = {"members": len(gn), "attributes": list(gn.attrs)}
            for leaf in gn:
                name = f"{group}/{leaf}"
                if group == STORAGE and name != POLYGON_AREA:
                    continue
                if leaf not in gw:
                    report["differences"].append(f"{name}: missing")
                    continue
                a, b = dataset_info(gw[leaf]), dataset_info(gn[leaf])
                diff = [k for k in b if a[k] != b[k]]
                report["datasets"][name] = {"identical": not diff, "differs_in": diff,
                                            "elements": int(np.prod(b["shape"]))}
                if diff:
                    report["differences"].append(f"{name}: {', '.join(diff)}")
    report["identical"] = not report["differences"]
    return report


def strip(source: Path, out: Path) -> None:
    if out.exists():
        raise FileExistsError(out)
    shutil.copyfile(source, out)
    with h5py.File(out, "r+") as f:
        for group in GROUPS[:2]:
            if group in f:
                del f[group]
        props = f[GROUPS[2]]
        for leaf in list(props):
            del props[leaf]
        if "ICS" in props.attrs:
            del props.attrs["ICS"]
        for group in CONNECTIVITY:
            if group in f:
                del f[group]
        if POLYGON_AREA in f:
            del f[POLYGON_AREA]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("first", type=Path)
    ap.add_argument("second", type=Path)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--strip", action="store_true")
    args = ap.parse_args()
    if args.strip:
        strip(args.first, args.second)
        return 0
    report = compare(args.first, args.second)
    text = json.dumps(report, indent=2)
    if args.json:
        args.json.write_text(text, encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("identical", "differences")}, indent=2))
    print(f"{len(report['datasets'])} datasets compared, "
          f"{sum(v['elements'] for v in report['datasets'].values())} elements")
    return 0 if report["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
