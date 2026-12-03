"""Workstream K driver: controlled terrain-modification cases with native HEC-RAS 7.0.1 oracles.

Every HEC-RAS action goes through RAS Commander (`RasMap.recompute_property_tables`); every
modification is written with `RasTerrainModWriter` (ras-commander `main`).

    python tm.py make <case> <spec.json>    copy a base project, write the modifications
    python tm.py oracle <case>              native 7.0.1 Mapper recompute -> <g>.oracle.hdf
    python tm.py diff <case> [<other>]      oracle vs the base oracle (what the modification changed)
    python tm.py rust <case> [args...]      ras-preprocess all <oracle> --compare --report

Spec: {"base": "muncie", "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf",
       "register_rasmap": true, "mods": [{"kind": "polygon", ...writer kwargs}, ...]}
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(r"a local work folder")
CLI = Path(os.environ.get("RAS_PREPROCESS_BIN", r"a local work folder"))
VERSION = "7.0.1"


def case_dir(name: str) -> Path:
    return ROOT / "cases" / name


def load_spec(name: str) -> dict:
    return json.loads((case_dir(name) / "spec.json").read_text())


def proj(name: str) -> Path:
    return case_dir(name) / "src"


def log(name: str, msg: str) -> None:
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{name}] {msg}"
    print(line, flush=True)
    with (case_dir(name) / "log.txt").open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def make(name: str, spec_path: str) -> None:
    from ras_commander.terrain.RasTerrainModWriter import RasTerrainModWriter as W

    spec = json.loads(Path(spec_path).read_text())
    d = case_dir(name)
    if d.exists():
        raise SystemExit(f"{d} exists")
    shutil.copytree(ROOT / "base" / spec["base"], d / "src")
    (d / "spec.json").write_text(json.dumps(spec, indent=1))
    p = d / "src"
    terrain = p / spec["terrain"]
    rasmap = next(p.glob("*.rasmap"))
    reg = spec.get("register_rasmap", True)
    for m in spec["mods"]:
        kw = dict(m)
        kind = kw.pop("kind")
        if kind == "polygon":
            W.add_modification_polygon(terrain, rasmap_path=rasmap if reg else None, **kw)
        elif kind == "channel":
            W.add_channel_modification(terrain, rasmap, **kw)
        elif kind == "high_ground":
            W.add_high_ground_modification(terrain, rasmap, **kw)
        elif kind == "fill_surface":
            W.add_fill_surface_modification(terrain, rasmap, **kw)
        elif kind == "ellipse":
            W.add_ellipse_modification(terrain, rasmap, **kw)
        else:
            raise SystemExit(f"unknown kind {kind}")
        log(name, f"wrote {kind} {kw.get('name')}")
    if not reg:
        # Undo any .rasmap registration: restore the base .rasmap.
        shutil.copy2(ROOT / "base" / spec["base"] / rasmap.name, rasmap)
        log(name, "restored base .rasmap (HDF-only modification)")


def oracle(name: str) -> None:
    from ras_commander import RasMap

    spec = load_spec(name)
    p = proj(name)
    g_text = p / spec["geom"]
    prj = next(p.glob("*.prj"))
    g_hdf = p / f"{spec['geom']}.hdf"
    shutil.copy2(ROOT / "base" / spec["base"] / f"{spec['geom']}.hdf", g_hdf)
    log(name, "recompute_property_tables (7.0.1)")
    t0 = time.perf_counter()
    RasMap.recompute_property_tables(prj, g_text, hecras_version=VERSION)
    wall = time.perf_counter() - t0
    out = p / f"{spec['geom']}.oracle.hdf"
    shutil.copy2(g_hdf, out)
    with h5py.File(out, "r") as f:
        fv = f.attrs.get("File Version")
    log(name, f"oracle done {wall:.1f} s, File Version {fv!r}")
    rec = {"case": name, "wall_s": round(wall, 2), "file_version": str(fv),
           "sha256": hashlib.sha256(out.read_bytes()).hexdigest()}
    (case_dir(name) / "oracle.json").write_text(json.dumps(rec, indent=1))


TRACK = ["Faces Profile Info", "Faces Profile Values", "FacePoints Elevation", "Faces Area Elevation Info",
         "Faces Area Elevation Values", "Faces Minimum Elevation", "Faces Low Elevation Centroid",
         "Cells Volume Elevation Info", "Cells Volume Elevation Values", "Cells Minimum Elevation",
         "Cells Surface Area", "Cells Center Manning's n"]


def ragged(g, info, values):
    inf = g[info][()]
    val = g[values][()]
    return [val[s:s + n] for s, n in inf]


def diff(name: str, other: str | None = None) -> dict:
    spec = load_spec(name)
    a_path = proj(name) / f"{spec['geom']}.oracle.hdf"
    b_path = (proj(other) / f"{spec['geom']}.oracle.hdf") if other else ROOT / "base" / f"{spec['base']}.oracle.hdf"
    out = {"case": name, "against": str(b_path), "areas": {}}
    with h5py.File(a_path, "r") as fa, h5py.File(b_path, "r") as fb:
        for area in fa["Geometry/2D Flow Areas"]:
            ga = fa[f"Geometry/2D Flow Areas/{area}"]
            if not isinstance(ga, h5py.Group) or "Faces Profile Info" not in ga:
                continue
            gb = fb[f"Geometry/2D Flow Areas/{area}"]
            r = {}
            for pref, info, vals in [("faces_profile", "Faces Profile Info", "Faces Profile Values"),
                                     ("faces_table", "Faces Area Elevation Info", "Faces Area Elevation Values"),
                                     ("cells_table", "Cells Volume Elevation Info", "Cells Volume Elevation Values")]:
                xa, xb = ragged(ga, info, vals), ragged(gb, info, vals)
                d = [i for i, (u, v) in enumerate(zip(xa, xb)) if u.shape != v.shape or
                     u.astype(np.float32).tobytes() != v.astype(np.float32).tobytes()]
                r[pref] = {"n": len(xa), "differ": len(d), "first": d[:400]}
            for k in ["FacePoints Elevation", "Faces Minimum Elevation", "Cells Minimum Elevation"]:
                u, v = ga[k][()], gb[k][()]
                d = np.nonzero(u.tobytes() != v.tobytes() if False else (u.view(np.uint32) != v.view(np.uint32)))[0]
                r[k] = {"n": int(u.size), "differ": int(d.size), "first": d[:400].tolist()}
            out["areas"][area] = r
    (case_dir(name) / "diff.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1)[:4000])
    return out


def rust(name: str, extra: list[str]) -> None:
    spec = load_spec(name)
    o = proj(name) / f"{spec['geom']}.oracle.hdf"
    rep = case_dir(name) / "rust-report.json"
    args = [str(CLI), "all", str(o), "--compare", "--report", str(rep), "--threads", "8"] + extra
    t0 = time.perf_counter()
    r = subprocess.run(args, capture_output=True, text=True)
    log(name, f"rust rc={r.returncode} wall={time.perf_counter() - t0:.2f} s")
    print(r.stdout[-6000:])
    print(r.stderr[-3000:])


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "make":
        make(sys.argv[2], sys.argv[3])
    elif cmd == "oracle":
        oracle(sys.argv[2])
    elif cmd == "diff":
        diff(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
    elif cmd == "rust":
        rust(sys.argv[2], sys.argv[3:])
    else:
        raise SystemExit(__doc__)
