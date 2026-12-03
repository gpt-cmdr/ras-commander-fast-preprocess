"""Workstream M regression: every workstream K and L controlled/transplanted case 
Scott AFB (`all`) and, with --upgu, Upper Guadalupe 3 (`stage1 --compare`), compared with their
native 7.0.1 oracles. Bundles are deleted after comparison.

    python regress.py <ras-preprocess.exe> <out.json> [--upgu] [--only case,case]

Per case: number of differing rows/elements per dataset (0 everywhere = bitwise).
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "terrain_mods_l"))
from accept import compare  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # noqa: E402  (FAST_PREPROCESS_ORACLE_ROOT; read-only here)

K = Path(r"a local work folder")
L = Path(r"a local work folder")
WORK = Path(os.environ.get("REGRESS_WORK", r"a local work folder"))
K_CASES = ["p1", "p2", "p1t", "p2t", "p5t", "p6t", "p7t", "c0t", "c1t", "c2t", "c3t", "c4t", "i_chan", "i_levee",
           "j_bend_flat", "j_bend_full", "j_bend_sym", "i_ell", "i_multi2", "be_multi"]
L_CASES = ["l1b", "l1bt", "l2", "l2t", "l3t", "t_elc", "t_safb", "t_ve", "t_upgu"] + [
    f"t_{m}_r{r}t" for m in ("elc", "safb", "ve", "upgu") for r in range(3)]
SAFB = ORACLE_ROOT / "usgs-safb" / "src" / "SAFB_RAS2D.g01.L.oracle.hdf"
J_ROOT = ORACLE_ROOT
J_CASES = ["be-g01", "be-g02", "be-g03", "be-g06", "be-g08", "be-g09", "be-g10", "be-g11", "be-g12", "be-g13",
           "be-g01-clcmfn", "be-g09-clcmfn", "muncie-g02", "muncie-g04", "chippewa-g01", "weise-g08", "davis-g02",
           "ebfe-maurepas", "ebfe-cummins10m"]
UPGU = ORACLE_ROOT / "ebfe-upgu3" / "src" / "UPGU3.g01.L.oracle.hdf"


def differing(acc: dict) -> dict:
    out = {}
    for area, r in acc.items():
        for k, v in r.items():
            n = v.get("rows_differ", v.get("differ"))
            if n:
                out[f"{area}/{k}"] = {"differ": n, "first": (v.get("first_rows") or v.get("first") or [])[:8],
                                      "max_abs": v.get("max_abs_same_count", v.get("max_abs")),
                                      "max_curve": v.get("max_curve_diff")}
    return out


def run_all(exe: str, oracle: Path, name: str) -> dict:
    bundle = WORK / name
    if bundle.exists():
        shutil.rmtree(bundle)
    p = subprocess.run([exe, "all", str(oracle), "--compare", "--out", str(bundle), "--threads", "8"],
                       capture_output=True, text=True)
    if p.returncode != 0:
        return {"error": p.stderr[-800:]}
    d = differing(compare(oracle, bundle))
    shutil.rmtree(bundle)
    return d


def main():
    exe, out = sys.argv[1], Path(sys.argv[2])
    only = None
    if "--only" in sys.argv:
        only = set(sys.argv[sys.argv.index("--only") + 1].split(","))
    WORK.mkdir(parents=True, exist_ok=True)
    res = {}
    for root, cases in ((K, K_CASES), (L, L_CASES)):
        for c in cases:
            if only and c not in only:
                continue
            oracle = next((root / c / "src").glob("*.oracle.hdf"))
            res[c] = run_all(exe, oracle, c)
            print(c, "bitwise" if not res[c] else res[c], flush=True)
    if "--j" in sys.argv:
        for c in J_CASES:
            if only and c not in only:
                continue
            src = J_ROOT / c / "src"
            # Chippewa: the copy whose Land Cover Filename points at the layer file.
            o = next(src.glob("*.g??.oracle-lcref.hdf"), None) or next(src.glob("*.g??.oracle.hdf"))
            res["J:" + c] = run_all(exe, o, c)
            print("J:" + c, "bitwise" if not res["J:" + c] else res["J:" + c], flush=True)
    if not only or "safb" in only:
        res["safb"] = run_all(exe, SAFB, "safb")
        print("safb", res["safb"], flush=True)
    if "--upgu" in sys.argv:
        rep = WORK / "upgu.json"
        p = subprocess.run([exe, "stage1", str(UPGU), "--compare", "--threads", "8", "--out", str(WORK / "upgu.hdf")],
                           capture_output=True, text=True)
        (WORK / "upgu.hdf").unlink(missing_ok=True)
        par = json.loads(p.stdout)["areas"][0]["parity"]
        res["upgu3_stage1"] = {k: par[k] for k in ("faces", "bitwise_faces", "count_mismatch_faces", "value_mismatch_faces",
                                                    "max_station_abs_diff", "max_elevation_abs_diff",
                                                    "facepoints_elevation_bitwise", "facepoints_elevation_total")}
        res["upgu3_stage1"]["first"] = [m["face"] for m in par["first_mismatches"]][:10]
        print("upgu3", res["upgu3_stage1"], flush=True)
    out.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
