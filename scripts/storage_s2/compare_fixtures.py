"""Record the per-dataset comparison of every S2 and D1 fixture with native HEC-RAS 7.0.2.

Runs ``ras-preprocess xs-htab <g.hdf> --compare`` on each fixture and writes one JSON
with, per fixture, the connectivity summary and the status of every dataset and group
attribute (connectivity, ``Polygon Area`` and the D1 cross-section tables).

Usage::

    python scripts/storage_s2/compare_fixtures.py RAS_PREPROCESS_EXE OUT.json
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

S2 = Path(r"a local work folder")
D1 = Path(r"a local work folder")
D1_CASES = {"eagle": "BaldEagle.g01.hdf", "bridge": "beaver.g01.hdf", "junction": "JunctionHydraulics.g01.hdf",
            "obstruction": "beaver.g01.hdf", "westfork": "WF_WestForkCalcasieu.g01.hdf",
            "xs-round3-constructed": "JunctionHydraulics.g03.hdf",
            "xs-round4-constructed": "JunctionHydraulics.g03.hdf"}


def main() -> int:
    exe, out = sys.argv[1], Path(sys.argv[2])
    cases = {}
    for d in sorted(p for p in S2.iterdir() if p.is_dir() and not p.name.endswith(".staging")):
        meta = json.loads((d / "native.json").read_text(encoding="utf-8"))
        cases[f"s2/{d.name}"] = d / meta["geometry"]
    for case, name in D1_CASES.items():
        cases[f"d1/{case}"] = D1 / case / name
    record = {}
    for case, path in cases.items():
        run = subprocess.run([exe, "xs-htab", str(path), "--compare", "--power-body", "l9"],
                             capture_output=True, text=True, check=True)
        report = json.loads(run.stdout)
        record[case] = {
            "geometry": str(path),
            "connectivity": report["connectivity"],
            "datasets": {k: v.get("detail", v["status"]) if v["status"] != "bitwise" else "bitwise"
                         for k, v in report["datasets"].items()},
        }
        c = report["connectivity"]
        print(f"{case}: connectivity {c['status']} {c['bitwise']}/{c['compared']}, "
              f"{sum(v == 'bitwise' for v in record[case]['datasets'].values())}/{len(record[case]['datasets'])} datasets bitwise")
    out.write_text(json.dumps(record, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
