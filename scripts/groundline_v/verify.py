"""Workstream V: the Rust engine's ground-line system rule against native 7.0.1 and 7.0.2.

The engine always follows HEC-RAS 7.0.2's fix of the 7.0.1 ground-line ``System Name`` defect
(``docs/native-defects.md`` V-1); there is no 7.0.1 mode. For each case, stages
(``stage_local.py``) local copies of the native 7.0.2 Mapper recompute (``q702-r1``,
workstream U) and of the 7.0.1 oracle, then runs ``ras-preprocess all --compare --out`` on each
and compares every bundle dataset (every 2D table the engine writes) bitwise with both native
files (``validation_sweep.compare_bundle``). It also records the report's ``notices``. The
sources are only read.

The committed ``evidence/*.json`` records predate the removal of ``--target-ras-version`` (they
hold runs under both the former 7.0.2 and 7.0.1 targets) and are kept as history; rerunning this
script replaces them with records of the current engine.

    python scripts/groundline_v/verify.py controlled [ids...]
    python scripts/groundline_v/verify.py real [ids...]
    python scripts/groundline_v/verify.py summary

Environment: ``RAS_PREPROCESS_BIN`` (the CLI under test), ``WS_V_ROOT`` (local work root,
default `a local work folder`), and ``FAST_PREPROCESS_QUAL_ORACLE_ROOT``
(read-only qualification archive root, containing ``cases``). Records go to ``scripts/groundline_v/evidence``.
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

WS = Path(os.environ.get("WS_V_ROOT", r"a local work folder"))
CLI = Path(os.environ.get("RAS_PREPROCESS_BIN", str(WS / "target" / "release" / "ras-preprocess.exe")))
QUAL = Path(os.environ.get("FAST_PREPROCESS_QUAL_ORACLE_ROOT")
            or r"a local work folder") / "cases"
TM2 = Path(r"a local work folder")
EVIDENCE = HERE / "evidence"

CONTROLLED = ["l1", "l1b", "l1bt", "l1t", "l2", "l2t", "l3t"]
# Real models: native 7.0.2 r1 only (7.0.2 is bitwise with the 7.0.1 oracles there, workstream U).
REAL = {"safb": "SAFB_RAS2D.g01", "upgu3": "UPGU3.g01", "elc": "EC_ELouisianaCoastal.g03",
        "cummins10m": "Cummins2D.g01", "muncie-g02": "Muncie.g02", "be-g09": "BaldEagleDamBrk.g09"}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def stage(src_hdf: Path, dest: Path, name: str) -> Path:
    """A local copy of `src_hdf` and its inputs under `dest`, renamed `name` (read-only source)."""
    out = dest / name
    if out.is_file() and out.stat().st_size == src_hdf.stat().st_size:
        return out
    r = subprocess.run([sys.executable, str(SCRIPTS / "stage_local.py"), str(src_hdf), str(dest)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"stage_local {src_hdf}: {r.stderr[-2000:]}")
    staged = dest / src_hdf.name
    if staged != out:
        staged.replace(out)
    return out


def run(g: Path, work: Path) -> dict:
    d = work / f"rust-{g.stem}"
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    args = ["all", str(g), "--compare", "--report", str(d / "report.json"),
            "--threads", "8", "--sort", "introsort", "--mode", "native", "--out", str(d / "bundle")]
    t0 = time.perf_counter()
    r = subprocess.run([str(CLI), *args], capture_output=True, text=True, encoding="utf-8", errors="replace")
    rec = {"args": args, "rc": r.returncode, "wall_s": round(time.perf_counter() - t0, 2),
           "stderr_tail": r.stderr[-1500:]}
    if r.returncode == 0:
        rep = json.loads((d / "report.json").read_text(encoding="utf-8"))
        rec["report_notices"] = [{"id": n.get("id"), "layers": n.get("layers")} for n in rep.get("notices", [])]
        man = json.loads((d / "bundle" / "manifest.json").read_text(encoding="utf-8"))
        rec["manifest_notices"] = [{"id": n.get("id"), "layers": n.get("layers")} for n in man.get("notices", [])]
        rec["bundle"] = d / "bundle"
    return rec


def summarize(cmp: dict) -> dict:
    differs = {k: {kk: v.get(kk) for kk in ("stage", "status", "mismatched_rows", "mismatched_elements",
                                             "max_ulp", "first_mismatched_rows")}
               for k, v in cmp.items() if v.get("status") != "bitwise"}
    return {"datasets": len(cmp), "bitwise": len(cmp) - len(differs), "differs": differs}


def bundle_hash(bundle: Path) -> str:
    man = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    h = hashlib.sha256()
    for e in sorted(man["datasets"], key=lambda e: e["file"]):
        h.update(e["file"].encode())
        h.update(sha256(bundle / e["file"]).encode())
    return h.hexdigest()


def do_case(cid: str, natives: dict[str, Path]) -> dict:
    work = WS / "cases" / cid
    work.mkdir(parents=True, exist_ok=True)
    rec: dict = {"case": cid, "binary": str(CLI), "binary_sha256": sha256(CLI), "natives": {}, "runs": {}}
    staged = {}
    for ver, src in natives.items():
        g = stage(src, work / f"n{ver.replace('.', '')}", src.name)
        staged[ver] = g
        rec["natives"][ver] = {"source": str(src), "staged": str(g), "sha256": sha256(g)}
    for in_ver, g in staged.items():
        r = run(g, work)
        key = f"input {in_ver}"
        b = r.pop("bundle", None)
        if b is not None:
            r["bundle_sha"] = bundle_hash(b)
            r["vs_native"] = {v: summarize(compare_bundle(b, n)) for v, n in staged.items()}
            shutil.rmtree(b.parent)
        rec["runs"][key] = r
        vs = {v: f"{s['bitwise']}/{s['datasets']}" for v, s in r.get("vs_native", {}).items()}
        print(f"[{cid}] {key}: rc={r['rc']} {vs} notices={r.get('report_notices')}", flush=True)
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    (EVIDENCE / f"{cid}.json").write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")
    return rec


def main() -> None:
    cmd, ids = sys.argv[1], sys.argv[2:]
    if cmd == "controlled":
        for c in ids or CONTROLLED:
            do_case(c, {"7.0.2": QUAL / f"l-{c}" / "proj" / "Muncie.g02.q702-r1.hdf",
                        "7.0.1": TM2 / c / "src" / "Muncie.g02.oracle.hdf"})
    elif cmd == "real":
        for c in ids or list(REAL):
            do_case(c, {"7.0.2": QUAL / c / "proj" / f"{REAL[c]}.q702-r1.hdf"})
    elif cmd == "summary":
        for p in sorted(EVIDENCE.glob("*.json")):
            rec = json.loads(p.read_text(encoding="utf-8"))
            for k, r in rec["runs"].items():
                vs = {v: f"{s['bitwise']}/{s['datasets']}" for v, s in r.get("vs_native", {}).items()}
                print(f"{rec['case']:12s} {k:28s} rc={r['rc']} {vs} {r.get('bundle_sha', '')[:12]}")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
