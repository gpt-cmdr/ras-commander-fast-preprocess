"""Freeze the round-5 constructed native runs as the `xs-round5-constructed` fixture.

Copies native files only (the constructed text geometry, the native geometry HDF,
the run file and the plan that was run) from the two native runs and writes
`native.json` with the same hashing as `xs_htab_fixtures.py`.

Usage: python scripts/xs_round5_fixture.py [--source a local work folder]
       [--fixture-root a local work folder]
"""

import argparse
import json
import shutil
import stat
from pathlib import Path

from xs_htab_fixtures import inventory

CASE = "xs-round5-constructed"
RUNS = ("proj5", "proj5c")
FILES = (
    "JunctionHydraulics.g03",
    "JunctionHydraulics.g03.hdf",
    "JunctionHydraulics.x03",
    "JunctionHydraulics.p04",
    "JunctionHydraulics.u02",
    "JunctionHydraulics.prj",
)
README = """# Constructed 1D fixture: XS round 5 (HEC-RAS 7.0.2)

Native inputs and native output only. Frozen by D1 with
`scripts/xs_round5_fixture.py`. No emulator or engine output.

Two native runs, each a geometry-only preprocessing of plan `04` (geometry `g03`)
through RAS Commander `GeomPreprocessor.run_geometry_preprocessor` (forced, one native
worker) on D:, with the project pruned to plan 04:

| Folder | Source | What it exercises |
|---|---|---|
| `proj5` | a local work folder | Upper 100: left levee at 120 on a rising face 79.9 -> 81.0, overtopped from 84.4 (Q2). Left Branch 96: right levee at 350 on a falling face 81.0 -> 79.9 (Q2). Lower 5: face at 100 from 95 down to 88, next point (101, 85), rows 88.7-90.7 below the mid-height (Q3). Upper 99: right bank on the last station with a rising face 83.0 -> 93.3, and a falling face 81.0 -> 75.0 on the left bank (Q4). |
| `proj5c` | a local work folder | As `proj5`, with Right Branch 8 and 7 lowered to an 87-ft top and Right Branch 8 given an honoured HTAB request to 109.9 (`XS HTab Starting El and Incr=68.9,1, 40`): a blank nonpermanent crest is excluded from the cell elevation range (Q5, 6.5). |

Each folder holds the constructed text geometry `JunctionHydraulics.g03`, the native
geometry HDF `JunctionHydraulics.g03.hdf`, the native run file `JunctionHydraulics.x03`
(8-character text the preprocessor read) and the plan, unsteady flow and project files
as left by the run. `native.json` lists shape, dtype and SHA-256 of the raw bytes of
every 1D dataset of both geometry HDFs.
"""


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path(r"a local work folder"))
    p.add_argument("--fixture-root", type=Path, default=Path(r"a local work folder"))
    args = p.parse_args()
    target = args.fixture_root / CASE
    staging = target.with_name(target.name + ".staging")
    if target.exists():
        raise FileExistsError(target)
    if staging.exists():
        raise FileExistsError(staging)
    receipt = {}
    for run in RUNS:
        (staging / run).mkdir(parents=True)
        for name in FILES:
            src = args.source / run / name
            dst = staging / run / name
            shutil.copy2(src, dst)
        hdf = staging / run / "JunctionHydraulics.g03.hdf"
        datasets = inventory(hdf)
        if datasets != inventory(args.source / run / "JunctionHydraulics.g03.hdf"):
            raise ValueError(f"fixture copy verification failed: {hdf}")
        receipt[f"{run}/JunctionHydraulics.g03.hdf"] = {"datasets": datasets, "source": str(args.source / run)}
    (staging / "README.md").write_text(README, encoding="utf-8")
    (staging / "native.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    for path in staging.rglob("*"):
        if path.is_file():
            path.chmod(stat.S_IREAD)
    staging.rename(target)
    print(json.dumps({k: len(v["datasets"]) for k, v in receipt.items()}))


if __name__ == "__main__":
    main()
