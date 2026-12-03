"""D-4 partition study: every native worker-limit run against the candidate mask partitions.

For each native run (geometry HDF) and each candidate partition (a ``stage2_bench --dump`` of
the engine), lists the real cells whose Composite LC values differ bitwise in any per-cell
dataset (``Cells Center Manning's n`` and every infiltration / percent impervious parameter and
classification present). Candidates:

* ``one-mask``: one mask carried through every real cell (the engine default after this study);
* ``4000``: a fresh mask every 4,000 cells (the engine default of workstream X, ``1ac55d7``);
* ``10000``: a fresh mask every 10,000 cells.

    python scripts/d4_partition/summarize.py <spec.json> <out.json>

``spec.json``: ``{"cases": {"<id>": {"real_cells": N, "dumps": {"one-mask": path, ...},
"runs": [{"label": str, "limit": int, "hdf": path, "source": str}, ...]}}}``.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cellcmp import native_cells, read_dump  # noqa: E402


def differing(dump: dict, nat: dict, real: int) -> list[int]:
    cells: set[int] = set()
    for key, v in dump.items():
        if key == "face_n" or key not in nat:
            continue
        m = min(real, v.size, nat[key].size)
        cells |= set(np.flatnonzero(v[:m] != nat[key][:m]).tolist())
    return sorted(cells)


def main() -> None:
    spec = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out = {"defect": "D-4", "hecras_version": "7.0.1", "host": "a CLB host, 8 logical CPUs",
           "method": __doc__.strip().splitlines()[0], "cases": {}}
    for cid, c in spec["cases"].items():
        dumps = {k: read_dump(Path(p)) for k, p in c["dumps"].items()}
        rows = []
        for r in c["runs"]:
            nat = native_cells(Path(r["hdf"]))[1]
            row = {k: v for k, v in r.items() if k != "hdf"}
            row["datasets_compared"] = sorted(k for k in dumps["one-mask"] if k in nat and k != "face_n")
            for k, d in dumps.items():
                diff = differing(d, nat, c["real_cells"])
                row[f"vs_{k}"] = {"cells": len(diff), "first": diff[:12]}
            rows.append(row)
            print(cid, r["label"], r["limit"], {k: row[f"vs_{k}"]["cells"] for k in dumps}, flush=True)
        out["cases"][cid] = {"real_cells": c["real_cells"], "runs": rows}
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
