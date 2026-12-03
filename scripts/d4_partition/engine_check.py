"""Engine against native for the D-4 partition study: default (1 worker) and a pre-change binary.

For each case, writes an ``all --out`` bundle with the new binary (default: native, 1 worker) and
with the old binary (``--mode native``), then compares each bundle bitwise with the case's
oracle and with every extra native HDF (e.g. the worker-limit reruns of ``native_workers.py``),
dataset by dataset (``validation_sweep.compare_bundle``).

    python scripts/d4_partition/engine_check.py <case-id> <oracle.hdf> [--native run.hdf ...] [--out evidence.json]

Environment: ``NEW_BIN`` (default `a local work folder`),
``OLD_BIN`` (default the ``45a5804`` build of workstream X,
`a local work folder`, whose ``--mode native``
output X showed byte-identical to the ``511fcb9`` default).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from data_roots import require_local  # noqa: E402
from validation_sweep import compare_bundle  # noqa: E402

LOCAL = Path(r"a local work folder")
NEW = Path(os.environ.get("NEW_BIN", str(LOCAL / "target-h" / "release" / "ras-preprocess.exe")))
OLD = Path(os.environ.get("OLD_BIN", str(LOCAL / "ws_d45" / "target" / "release" / "ras-preprocess.exe")))


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def summarize(cmp: dict) -> dict:
    diff = {k: v for k, v in cmp.items() if v.get("status") != "bitwise"}
    return {"datasets": len(cmp), "bitwise": len(cmp) - len(diff),
            "differs": {k: {kk: v.get(kk) for kk in ("status", "n_diff", "max_abs", "first", "first_diff_index")
                            if kk in v} | {"raw": {kk: vv for kk, vv in v.items() if kk != "status"}}
                        for k, v in diff.items()}}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("oracle", type=Path)
    ap.add_argument("--native", nargs="*", type=Path, default=[])
    ap.add_argument("--work", type=Path, default=LOCAL / "ws_d4" / "bundles")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    work = require_local(a.work / a.case, "bundle folder")
    rec = {"case": a.case, "oracle": str(a.oracle), "oracle_sha256": sha256(a.oracle), "runs": {}}
    for tag, binary, extra in (("new-default", NEW, []), ("old-native", OLD, ["--mode", "native"])):
        d = work / tag
        if d.exists():
            shutil.rmtree(d)
        d.parent.mkdir(parents=True, exist_ok=True)
        args = [str(binary), "all", str(a.oracle), "--threads", "8", "--sort", "introsort", "--out", str(d), *extra]
        t0 = time.perf_counter()
        r = subprocess.run(args, capture_output=True, text=True, encoding="utf-8", errors="replace")
        run = {"binary": str(binary), "binary_sha256": sha256(binary), "args": args[1:], "rc": r.returncode,
               "wall_s": round(time.perf_counter() - t0, 1)}
        if r.returncode != 0:
            run["stderr_tail"] = r.stderr[-1500:]
        else:
            man = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
            run["notices"] = [n.get("id") for n in man.get("notices") or []]
            run["corrections"] = man.get("corrections")
            run["vs"] = {p.name if p != a.oracle else "oracle": summarize(compare_bundle(d, p))
                         for p in [a.oracle, *a.native]}
        rec["runs"][tag] = run
        shutil.rmtree(d, ignore_errors=True)
        print(tag, {k: (v["bitwise"], v["datasets"], sorted(v["differs"])) for k, v in run.get("vs", {}).items()},
              flush=True)
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
