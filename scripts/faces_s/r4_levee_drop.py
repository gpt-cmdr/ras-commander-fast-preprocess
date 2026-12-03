"""Workstream S, R-4: does native drop the `q_1100_after` levee layer every time, and with one levee?

    MKCASE_ROOT=a local work folder python r4_levee_drop.py <out.json> [repeats]

Builds fresh copies of the workstream P case (`endmc-fix/cases/q_1100_after/spec.json`) through
`scripts/terrain_mods_l/mkcase.py all` (RAS Commander `RasMap.recompute_property_tables`; Ras.exe
and RasProcess.exe are never called):
- `rep{k}`: the unchanged spec, `repeats` times;
- `f1only`, `f2only`: one of the two levees, all 1,110 control points kept;
- `f1only_c200`: the first levee with the 210-point control set of `q_200_after`.

Per run: whether the levee shows in the faces it crosses (face 1216's profile maximum, and the
faces whose `Faces Profile` differs from bare terrain), and the sha256 of the computed datasets.
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
MKCASE = HERE.parent / "terrain_mods_l" / "mkcase.py"
SRC = Path(r"a local work folder")
BARE = Path(r"a local work folder")
ROOT = Path(os.environ["MKCASE_ROOT"])


def profiles(p: Path):
    with h5py.File(p, "r") as f:
        g = f["Geometry/2D Flow Areas"]
        area = next(a for a in g if isinstance(g[a], h5py.Group) and "Faces Profile Info" in g[a])
        info = g[area]["Faces Profile Info"][()]
        vals = g[area]["Faces Profile Values"][()]
        h = hashlib.sha256()
        for d in ("Faces Profile Values", "Faces Area Elevation Values", "Cells Volume Elevation Values",
                  "Faces Minimum Elevation", "Cells Minimum Elevation"):
            h.update(g[area][d][()].tobytes())
        return [vals[s:s + n] for s, n in info[:, :2]], h.hexdigest()


def run(case: str, spec: dict) -> dict:
    d = ROOT / "cases" / case
    if d.exists():
        import shutil
        shutil.rmtree(d)
    d.parent.mkdir(parents=True, exist_ok=True)
    sp = d.parent / f"{case}.spec.json"
    sp.write_text(json.dumps(spec))
    p = subprocess.run([sys.executable, str(MKCASE), "all", case, str(sp)], capture_output=True, text=True,
                       env={**os.environ, "MKCASE_ROOT": str(ROOT)})
    oracle = next((d / "src").glob("*.oracle.hdf"), None)
    rec = {"case": case, "rc": p.returncode, "tail": p.stdout[-300:] + p.stderr[-300:]}
    if oracle is None:
        return rec
    prof, sha = profiles(oracle)
    bare, _ = profiles(BARE)
    differ = [i for i, (a, b) in enumerate(zip(prof, bare)) if a.shape != b.shape or (a != b).any()]
    rec.update({"sha256_computed": sha, "faces_differing_from_bare": len(differ), "first": differ[:12],
                "face1216_max": float(prof[1216][:, 1].max())})
    return rec


def main():
    out = Path(sys.argv[1])
    repeats = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    base = json.loads((SRC / "q_1100_after" / "spec.json").read_text())
    c200 = json.loads((SRC / "q_200_after" / "spec.json").read_text())["layers"][0]["control_points"]
    res = []
    for k in range(repeats):
        res.append(run(f"rep{k}", base))
        print(json.dumps(res[-1]), flush=True)
    for name, keep, cps in (("f1only", [0], None), ("f2only", [1], None), ("f1only_c200", [0], c200),
                            ("both_c200", [0, 1], c200)):
        s = copy.deepcopy(base)
        lay = s["layers"][0]
        lay["features"] = [lay["features"][i] for i in keep]
        if cps is not None:
            lay["control_points"] = cps
        res.append(run(name, s))
        print(json.dumps(res[-1]), flush=True)
    out.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
