"""Workstream W: rotated-ellipse Stage 1 against native HEC-RAS 7.0.2, and regression.

For each case, runs ``ras-preprocess all --compare --out --threads 8 --sort introsort --mode
native`` (and, for the ellipse cases, again with ``--correct-rotated-ellipse-crossings``) on a
local staged native file and compares every bundle dataset bitwise with it
(``validation_sweep.compare_bundle``). The bundle hash is compared with workstream V's record of
the same input (``scripts/groundline_v/evidence``), made before this workstream, to show that
nothing else changed. Sources are only read.

    python scripts/ellipse_w/verify.py ellipse      w_rot w_edge w_multi l1 l1t (+ the flag)
    python scripts/ellipse_w/verify.py regression   workstream V's controlled and real cases
    python scripts/ellipse_w/verify.py summary

Environment: ``RAS_PREPROCESS_BIN`` (default the README's ``target-h`` release build). Records go
to ``scripts/ellipse_w/evidence``. Native work trees: `a local work folder`
(new cases) and ``...\\ws_v`` (workstream V's staged copies).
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
CLI = Path(os.environ.get("RAS_PREPROCESS_BIN", str(LOCAL / "target-h" / "release" / "ras-preprocess.exe")))
WSE = LOCAL / "ws_ellipse"
WSV = LOCAL / "ws_v"
EVIDENCE = HERE / "evidence"
V_EVIDENCE = SCRIPTS / "groundline_v" / "evidence"
FLAG = "--correct-rotated-ellipse-crossings"

ELLIPSE = {c: WSE / "cases" / c / "src" / "Muncie.g02.oracle.hdf" for c in ("w_rot", "w_edge", "w_multi")}
ELLIPSE.update({c: WSV / "cases" / c / "n702" / "Muncie.g02.q702-r1.hdf" for c in ("l1", "l1t")})
REAL = {"safb": "SAFB_RAS2D.g01", "upgu3": "UPGU3.g01", "elc": "EC_ELouisianaCoastal.g03",
        "cummins10m": "Cummins2D.g01", "muncie-g02": "Muncie.g02", "be-g09": "BaldEagleDamBrk.g09"}
CONTROLLED = ["l1b", "l1bt", "l2", "l2t", "l3t"]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def bundle_hash(bundle: Path) -> str:
    man = json.loads((bundle / "manifest.json").read_text(encoding="utf-8"))
    h = hashlib.sha256()
    for e in sorted(man["datasets"], key=lambda e: e["file"]):
        h.update(e["file"].encode())
        h.update(sha256(bundle / e["file"]).encode())
    return h.hexdigest()


def summarize(cmp: dict) -> dict:
    differs = {k: {kk: v.get(kk) for kk in ("stage", "status", "mismatched_rows", "mismatched_elements",
                                             "max_abs_diff", "max_ulp")}
               for k, v in cmp.items() if v.get("status") != "bitwise"}
    return {"datasets": len(cmp), "bitwise": len(cmp) - len(differs), "differs": differs}


def run(g: Path, work: Path, tag: str, extra: list[str]) -> dict:
    d = work / f"w-{tag}"
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    args = ["all", str(g), "--compare", "--report", str(d / "report.json"), "--threads", "8",
            "--sort", "introsort", "--mode", "native", "--out", str(d / "bundle"), *extra]
    t0 = time.perf_counter()
    r = subprocess.run([str(CLI), *args], capture_output=True, text=True, encoding="utf-8", errors="replace")
    rec: dict = {"args": args, "rc": r.returncode, "wall_s": round(time.perf_counter() - t0, 2),
                 "stderr_corrections": [l for l in r.stderr.splitlines() if "correction" in l]}
    if r.returncode != 0:
        rec["stderr_tail"] = r.stderr[-1500:]
        return rec
    rep = json.loads((d / "report.json").read_text(encoding="utf-8"))
    man = json.loads((d / "bundle" / "manifest.json").read_text(encoding="utf-8"))
    rec["report_corrections"] = rep.get("corrections")
    rec["manifest_corrections"] = man.get("corrections")
    rec["corrected_faces"] = [a["stage1"].get("corrected_faces") for a in rep["areas"]]
    rec["stage1_max_station_abs_diff"] = [a["parity"]["stage1"].get("max_station_abs_diff") for a in rep["areas"]]
    rec["stage1_max_elevation_abs_diff"] = [a["parity"]["stage1"].get("max_elevation_abs_diff") for a in rep["areas"]]
    b = d / "bundle"
    rec["bundle_sha"] = bundle_hash(b)
    rec["vs_native"] = summarize(compare_bundle(b, g))
    shutil.rmtree(d)
    return rec


def v_bundle_sha(cid: str) -> str | None:
    """Workstream V's bundle hash of the same native 7.0.2 input (the engine before W)."""
    p = V_EVIDENCE / f"{cid}.json"
    if not p.is_file():
        return None
    runs = json.loads(p.read_text(encoding="utf-8"))["runs"]
    for k in ("input 7.0.2", "input 7.0.2, target 7.0.2"):
        if runs.get(k, {}).get("bundle_sha"):
            return runs[k]["bundle_sha"]
    return None


def do_case(cid: str, g: Path, flags: bool) -> dict:
    work = g.parent
    rec: dict = {"case": cid, "native": str(g), "native_sha256": sha256(g), "binary": str(CLI),
                 "binary_sha256": sha256(CLI), "runs": {}}
    rec["runs"]["native"] = run(g, work, "native", [])
    if flags:
        rec["runs"]["corrected"] = run(g, work, "corrected", [FLAG])
    prev = v_bundle_sha(cid)
    rec["workstream_v_bundle_sha"] = prev
    rec["unchanged_since_v"] = None if prev is None else prev == rec["runs"]["native"].get("bundle_sha")
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    (EVIDENCE / f"{cid}.json").write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")
    line(rec)
    return rec


def line(rec: dict) -> None:
    for k, r in rec["runs"].items():
        vs = r.get("vs_native", {})
        print(f"{rec['case']:11s} {k:9s} rc={r['rc']} bitwise {vs.get('bitwise')}/{vs.get('datasets')} "
              f"corrected_faces={r.get('corrected_faces')} maxst={r.get('stage1_max_station_abs_diff')} "
              f"maxz={r.get('stage1_max_elevation_abs_diff')} corrections={[c['layers'] for c in r.get('report_corrections') or []]} "
              f"unchanged_since_v={rec.get('unchanged_since_v') if k == 'native' else '-'}", flush=True)


def main() -> None:
    cmd, ids = sys.argv[1], sys.argv[2:]
    if cmd == "ellipse":
        for c in ids or list(ELLIPSE):
            do_case(c, ELLIPSE[c], flags=True)
    elif cmd == "regression":
        for c in ids or CONTROLLED + list(REAL):
            if c in REAL:
                g = WSV / "cases" / c / "n702" / f"{REAL[c]}.q702-r1.hdf"
            else:
                g = WSV / "cases" / c / "n702" / "Muncie.g02.q702-r1.hdf"
            do_case(c, g, flags=c in REAL)
    elif cmd == "summary":
        for p in sorted(EVIDENCE.glob("*.json")):
            line(json.loads(p.read_text(encoding="utf-8")))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
