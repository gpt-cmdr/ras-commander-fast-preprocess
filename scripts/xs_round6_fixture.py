"""Freeze the round-6 constructed native runs as the `xs-round6-constructed` fixture.

Copies native files only (the constructed text geometry, the native geometry HDF,
the run file and the plan that was run) from the two native runs and writes
`native.json` with the same hashing as `xs_htab_fixtures.py`.

Usage: python scripts/xs_round6_fixture.py [--source a local work folder]
       [--fixture-root a local work folder]
"""

import argparse
import json
import shutil
import stat
from pathlib import Path

from xs_htab_fixtures import inventory

CASE = "xs-round6-constructed"
RUNS = ("lid6", "zmn6")
FILES = (
    "JunctionHydraulics.g03",
    "JunctionHydraulics.g03.hdf",
    "JunctionHydraulics.x03",
    "JunctionHydraulics.p04",
    "JunctionHydraulics.u02",
    "JunctionHydraulics.prj",
)
README = r"""# Constructed 1D fixture: XS round 6 (HEC-RAS 7.0.2)

Native inputs and native output only. Frozen by D1
with `scripts/xs_round6_fixture.py`. No emulator or engine output.

Two native runs, each a geometry-only preprocessing of plan `04` (geometry `g03`)
through RAS Commander `GeomPreprocessor.run_geometry_preprocessor` (one native
worker) on D:, with the project pruned to plan 04 and `UNET Convert EG Bridges= 0`
(with `1`, Ras.exe stops at a modal notice on lidded geometry):

| Folder | Source | What it exercises |
|---|---|---|
| `lid6` | a local work folder | Five lidded sections (1.8). Left Branch 97 (V1): closed box, arched soffit 80-82, no Preissmann slot. Left Branch 96 (V2): the same box with banks 5/15, three n values and the slot. Left Branch 94 (V4): a ground hump touching a flat soffit. Left Branch 95 (V3) and Right Branch 10 (V5): partial lids over an open channel, with and without the slot. |
| `zmn6` | a local work folder | `ZMN` with one block over the thalweg (5): Right Branch 10 (nonpermanent, crest 90), 9 (permanent, crest 90), 8 (nonpermanent, crest 60, below the whole bed) and 7 (permanent, crest 60); and an HTAB start below the bed replaced by the Ras.exe defaults. |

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
