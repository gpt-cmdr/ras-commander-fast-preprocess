"""Workstream O driver: make the overlap cases (gen_overlap.py specs) with the workstream L case
writer, and run each native HEC-RAS 7.0.1 oracle twice through RAS Commander
(`RasMap.recompute_property_tables`, default single-worker pool), each run in a fresh process.

    python ocase.py make <case> <spec.json>
    python ocase.py oracle <case> <run>       run = 1 -> <g>.oracle.hdf, 2 -> <g>.oracle2.hdf
    python ocase.py all <case> <spec.json>    make, oracle 1, oracle 2, repeat comparison
    python ocase.py repeat <case>             compare the two oracles dataset by dataset

Cases live under a local work folder
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "terrain_mods_l"))
import mkcase  # noqa: E402

mkcase.ROOT = Path(r"a local work folder")


def oracle(name: str, run: int) -> None:
    from ras_commander import RasMap

    d = mkcase.case_dir(name)
    spec = json.loads((d / "spec.json").read_text())
    p = d / "src"
    g_text = p / spec["geom"]
    prj = next(p.glob("*.prj"))
    g_hdf = p / f"{spec['geom']}.hdf"
    shutil.copy2(mkcase.K_ROOT / "base" / spec["base"] / f"{spec['geom']}.hdf", g_hdf)
    mkcase.log(name, f"recompute_property_tables (7.0.1), run {run}")
    t0 = time.perf_counter()
    RasMap.recompute_property_tables(prj, g_text, hecras_version=mkcase.VERSION)
    wall = time.perf_counter() - t0
    out = p / f"{spec['geom']}.oracle{'' if run == 1 else run}.hdf"
    shutil.copy2(g_hdf, out)
    mkcase.log(name, f"oracle run {run} done {wall:.1f} s")
    rec = {"case": name, "run": run, "wall_s": round(wall, 2), "sha256": hashlib.sha256(out.read_bytes()).hexdigest()}
    (d / f"oracle{run}.json").write_text(json.dumps(rec, indent=1))


def datasets(f: h5py.File, prefix: str = "Geometry/2D Flow Areas") -> dict:
    out = {}

    def visit(n, o):
        if isinstance(o, h5py.Dataset):
            out[n] = o
    f[prefix].visititems(visit)
    return out


def repeat(name: str) -> dict:
    d = mkcase.case_dir(name)
    spec = json.loads((d / "spec.json").read_text())
    a = d / "src" / f"{spec['geom']}.oracle.hdf"
    b = d / "src" / f"{spec['geom']}.oracle2.hdf"
    res = {"case": name, "differ": {}}
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        da, db = datasets(fa), datasets(fb)
        res["datasets"] = len(da)
        for k in sorted(set(da) | set(db)):
            if k not in da or k not in db:
                res["differ"][k] = "missing"
                continue
            x, y = da[k][()], db[k][()]
            if x.shape != y.shape or x.tobytes() != y.tobytes():
                res["differ"][k] = f"{x.shape} vs {y.shape}" if x.shape != y.shape else int(np.sum(np.any((x != y).reshape(len(x), -1), axis=1)) if x.ndim else 1)
    res["identical"] = not res["differ"]
    (d / "repeat.json").write_text(json.dumps(res, indent=1))
    mkcase.log(name, f"native repeat identical: {res['identical']} {res['differ'] or ''}")
    return res


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "make":
        mkcase.make(sys.argv[2], sys.argv[3])
    elif cmd == "oracle":
        oracle(sys.argv[2], int(sys.argv[3]))
    elif cmd == "repeat":
        print(json.dumps(repeat(sys.argv[2]), indent=1))
    elif cmd == "all":
        mkcase.make(sys.argv[2], sys.argv[3])
        for run in (1, 2):
            subprocess.run([sys.executable, __file__, "oracle", sys.argv[2], str(run)], check=True)
        print(json.dumps(repeat(sys.argv[2]), indent=1))
    else:
        raise SystemExit(__doc__)
