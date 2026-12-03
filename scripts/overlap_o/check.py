"""Workstream O: compare the binary with each overlap case's native oracle (both runs).

    python check.py <ras-preprocess.exe> <out.json> [case,case] [--variants]

With --variants, also runs the order hypotheses through the temporary switches of the
experiment build (RAS_PP_O = union | face | union_bbox | id; RAS_PP_O4 = id); without it, only
the binary's own rule. Per case and oracle run: the differing datasets (none = bitwise).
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

CASES = Path(r"a local work folder")
WORK = Path(r"a local work folder")
ALL = ["o_c2", "o_c2t", "o_r2t", "o_c3t", "o_g4t", "o_g4t2", "o_be_c2", "o_be_r2"]
VARIANTS = {
    "rule": {},
    "s1_face": {"RAS_PP_O": "face"},
    "s1_union_bbox": {"RAS_PP_O": "union_bbox"},
    "s1_id": {"RAS_PP_O": "id"},
    "s4_id": {"RAS_PP_O4": "id"},
    "all_id": {"RAS_PP_O": "id", "RAS_PP_O4": "id"},
}


def differing(acc: dict) -> dict:
    out = {}
    for area, r in acc.items():
        for k, v in r.items():
            n = v.get("rows_differ", v.get("differ"))
            if n:
                out[f"{area}/{k}"] = {"differ": n, "first": (v.get("first_rows") or v.get("first") or [])[:10],
                                      "max_abs": v.get("max_abs_same_count", v.get("max_abs")),
                                      "max_curve": v.get("max_curve_diff")}
    return out


def maxima(acc: dict) -> dict:
    out = {}
    for area, r in acc.items():
        for k, v in r.items():
            out[f"{area}/{k}"] = {"rows": v.get("rows", v.get("elements")), "differ": v.get("rows_differ", v.get("differ")),
                                  "max_abs": v.get("max_abs_same_count", v.get("max_abs")),
                                  "max_ulp": v.get("max_ulp_same_count", v.get("max_ulp"))}
    return out


def run(exe: str, oracle: Path, tag: str, env_extra: dict, full: bool = False) -> dict:
    bundle = WORK / tag
    if bundle.exists():
        shutil.rmtree(bundle)
    env = dict(os.environ)
    for k in ("RAS_PP_O", "RAS_PP_O4"):
        env.pop(k, None)
    env.update(env_extra)
    p = subprocess.run([exe, "all", str(oracle), "--compare", "--out", str(bundle), "--threads", "8"],
                       capture_output=True, text=True, env=env)
    if p.returncode != 0:
        return {"error": p.stderr[-800:]}
    acc = compare(oracle, bundle)
    shutil.rmtree(bundle)
    return {"differ": differing(acc), **({"maxima": maxima(acc)} if full else {})}


def main():
    exe, out = sys.argv[1], Path(sys.argv[2])
    cases = ALL
    if len(sys.argv) > 3 and not sys.argv[3].startswith("--"):
        cases = sys.argv[3].split(",")
    variants = VARIANTS if "--variants" in sys.argv else {"rule": {}}
    WORK.mkdir(parents=True, exist_ok=True)
    res = {}
    for c in cases:
        src = CASES / c / "src"
        for run_no, pattern in ((1, "*.oracle.hdf"), (2, "*.oracle2.hdf")):
            hits = sorted(src.glob(pattern))
            if not hits:
                continue
            for vn, env in variants.items():
                r = run(exe, hits[0], f"{c}-{run_no}-{vn}", env, full=(vn == "rule"))
                res.setdefault(c, {}).setdefault(f"oracle{run_no}", {})[vn] = r
                d = r.get("differ", r)
                print(c, run_no, vn, "bitwise" if not d else {k: v["differ"] for k, v in d.items()} if "error" not in r else r, flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
