"""Check the engine's D-4 native rule against every native worker-limit run of a case.

For each run in ``<work>/runs.jsonl`` (``native_workers.py``), runs ``stage2_bench --workers
<limit> --processors <P>`` on ``<work>/src/<geometry>`` and compares every per-cell Composite LC
dataset with the run's HDF (``cellcmp``); also reports the one-mask rule (``--chunk`` max) as a
control. Writes a JSON record.

Usage:
    python scripts/d4_partition/schedule_check.py <work> <geometry.hdf name> --bench <stage2_bench.exe> --json out.json
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np

from cellcmp import native_cells, read_dump


def diff(dump: dict, nat: dict) -> list[int]:
    keys = [k for k in dump if k in nat and k != "face_n"]
    n = min(nat["cell_n"].size, dump["cell_n"].size)
    return np.unique(np.concatenate([np.flatnonzero(dump[k][:n] != nat[k][:n]) for k in keys])).tolist()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work", type=Path)
    ap.add_argument("geometry")
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--processors", type=int, default=8)
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    geom = a.work / "src" / a.geometry
    runs = [json.loads(line) for line in (a.work / "runs.jsonl").read_text().splitlines() if line.strip()]
    tmp = a.work / "schedule_check"
    tmp.mkdir(exist_ok=True)

    def bench(tag: str, extra: list[str]) -> dict:
        out = tmp / f"{tag}.bin"
        subprocess.run([str(a.bench), str(geom), "--threads", "8", "--repeats", "1", "--dump", str(out), *extra],
                       check=True, capture_output=True)
        return read_dump(Path(f"{out}.t8.bin"))

    one = bench("one-mask", ["--chunk", str(2**64 - 1)])
    rec = {"geometry": str(geom), "processors": a.processors, "runs": []}
    for r in runs:
        nat = native_cells(a.work / "runs" / r["file"])[1]
        eng = bench(f"w{r['limit']}", ["--workers", str(r["limit"]), "--processors", str(a.processors)])
        d_eng, d_one = diff(eng, nat), diff(one, nat)
        rec["runs"].append({"run": r["run"], "file": r["file"], "version": r.get("version"), "limit": r["limit"],
                            "engine_rule_cells_differing": len(d_eng), "engine_first": d_eng[:20],
                            "one_mask_cells_differing": len(d_one), "one_mask_first": d_one[:20]})
        print(f"{r['file']}: engine {len(d_eng)} {d_eng[:6]}, one-mask {len(d_one)} {d_one[:6]}", flush=True)
    if a.json:
        a.json.write_text(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
