"""Workstream X: native HEC-RAS is the Stage 2 default; D-4 and D-5 have opt-in corrections.

Checks that the change moved no bit. For each case, the engine before the change (``OLD``,
built from ``45a5804``) and after it (``NEW``) each write an ``all --out`` bundle, and the bundles
are compared dataset by dataset (SHA-256 of every raw file; bundle hash as in workstream V):

- ``native``: old ``--mode native`` vs new default (no flag);
- ``corrected``: old ``--mode corrected`` vs new ``--correct-composite-mask
  --correct-face-mann-overrides --units root``, and vs new hidden ``--mode corrected``;
- ``single`` (added after workstream X): new ``--correct-composite-mask`` alone and new
  ``--correct-face-mann-overrides`` alone, recorded against the native file only.

Each bundle is also compared bitwise with the native file (``validation_sweep.compare_bundle``).
The inputs are only read; Stage 2 fixtures are staged to ``WS`` first.

    python scripts/native_default_x/compare.py [ids...]

Environment: ``OLD_BIN``, ``NEW_BIN``, ``WS_X_ROOT`` (default `a local work folder`).
``X_EVIDENCE`` (default ``scripts/native_default_x/evidence``) is the record folder.
Records: ``<X_EVIDENCE>/<id>.json``. Workstream X's 12 records (``45a5804`` against ``511fcb9``)
are in ``scripts/native_default_x/evidence/``. The 2026-11-29 rerun (13 cases with
``be701-ga-full``; ``45a5804`` against the one-mask D-4 rule) is in ``evidence/d4-partition/x-regression/``.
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

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent
sys.path.insert(0, str(SCRIPTS))
from validation_sweep import compare_bundle  # noqa: E402

LOCAL = Path(r"a local work folder")
OLD = Path(os.environ.get("OLD_BIN", str(LOCAL / "ws_d45" / "target" / "release" / "ras-preprocess.exe")))
NEW = Path(os.environ.get("NEW_BIN", str(LOCAL / "target-h" / "release" / "ras-preprocess.exe")))
WS = Path(os.environ.get("WS_X_ROOT", str(LOCAL / "ws_x")))
EVIDENCE = Path(os.environ.get("X_EVIDENCE", str(HERE / "evidence")))
WSV = LOCAL / "ws_v" / "cases"

STAGE2 = {f"be701-{v}": Path(r"a local work folder") / root / f"be701-{v}" / "run1" / "BaldEagleDamBrk.g09.hdf"
          for root, vs in (("fixtures", ("base", "both", "clc", "mfn")), ("fixtures-i", ("dc", "ga-full")),
                           ("fixtures-d", ("ga-full-clc",)))
          for v in vs}
REAL = {"safb": "SAFB_RAS2D.g01", "upgu3": "UPGU3.g01", "elc": "EC_ELouisianaCoastal.g03",
        "cummins10m": "Cummins2D.g01", "muncie-g02": "Muncie.g02", "be-g09": "BaldEagleDamBrk.g09"}
REAL_PATHS = {c: WSV / c / "n702" / f"{g}.q702-r1.hdf" for c, g in REAL.items()}

RUNS = {
    "native": [("old", OLD, ["--mode", "native"]), ("new", NEW, [])],
    "corrected": [("old", OLD, ["--mode", "corrected"]),
                  ("new", NEW, ["--correct-composite-mask", "--correct-face-mann-overrides", "--units", "root"]),
                  ("new-alias", NEW, ["--mode", "corrected"])],
    # Each correction alone (new flags only; the old binary had no single-defect switch).
    "single": [("new-d4", NEW, ["--correct-composite-mask"]),
               ("new-d5", NEW, ["--correct-face-mann-overrides"])],
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def staged(cid: str, src: Path) -> Path:
    """A local copy of a Stage 2 fixture and its inputs (stage_local.py); real models are local already."""
    if cid in REAL_PATHS:
        return src
    dest = WS / "cases" / cid
    out = dest / src.name
    if not out.is_file():
        r = subprocess.run([sys.executable, str(SCRIPTS / "stage_local.py"), str(src), str(dest)],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"stage_local {src}: {r.stderr[-1500:]}")
    return out


def bundle(binary: Path, g: Path, d: Path, extra: list[str]) -> dict:
    if d.exists():
        shutil.rmtree(d)
    d.parent.mkdir(parents=True, exist_ok=True)
    args = [str(binary), "all", str(g), "--threads", "8", "--sort", "introsort", "--out", str(d), *extra]
    t0 = time.perf_counter()
    r = subprocess.run(args, capture_output=True, text=True, encoding="utf-8", errors="replace")
    rec = {"args": args[1:], "rc": r.returncode, "wall_s": round(time.perf_counter() - t0, 1)}
    if r.returncode != 0:
        rec["stderr_tail"] = r.stderr[-1500:]
        return rec
    man = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
    rec["files"] = {e["file"]: sha256(d / e["file"]) for e in man["datasets"]}
    rec["corrections"] = man.get("corrections")
    rec["notices"] = [n.get("id") for n in man.get("notices") or []]
    cmp = compare_bundle(d, g)
    rec["vs_native"] = {"datasets": len(cmp), "bitwise": sum(v.get("status") == "bitwise" for v in cmp.values()),
                        "differs": sorted(k for k, v in cmp.items() if v.get("status") != "bitwise")}
    return rec


def do_case(cid: str, src: Path) -> dict:
    g = staged(cid, src)
    rec: dict = {"case": cid, "input": str(src), "old_bin": str(OLD), "old_sha256": sha256(OLD),
                 "new_bin": str(NEW), "new_sha256": sha256(NEW), "groups": {}}
    for group, runs in RUNS.items():
        out = {}
        for tag, binary, extra in runs:
            d = WS / "runs" / cid / f"{group}-{tag}"
            out[tag] = bundle(binary, g, d, extra)
            shutil.rmtree(d, ignore_errors=True)
        ref = out.get("old", {}).get("files")
        if ref is not None:
            out["identical_to_old"] = {t: r.get("files") == ref for t, r in out.items() if t != "old"}
        rec["groups"][group] = out
        first = next(r for t, r in out.items() if t.startswith("new"))
        print(f"{cid:16s} {group:9s} identical_to_old={out.get('identical_to_old')} "
              f"vs_native={ {t: (r.get('vs_native') or {}).get('bitwise') for t, r in out.items() if isinstance(r, dict) and 'rc' in r} } "
              f"of {(first.get('vs_native') or {}).get('datasets')} "
              f"corrections={ {t: [c['id'] for c in r.get('corrections') or []] for t, r in out.items() if isinstance(r, dict) and 'rc' in r} } "
              f"notices={ {t: r.get('notices') for t, r in out.items() if isinstance(r, dict) and 'rc' in r} }",
              flush=True)
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    (EVIDENCE / f"{cid}.json").write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")
    return rec


def main() -> None:
    cases = {**STAGE2, **REAL_PATHS}
    for cid in sys.argv[1:] or list(cases):
        do_case(cid, cases[cid])


if __name__ == "__main__":
    main()
