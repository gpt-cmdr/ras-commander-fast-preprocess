"""Collect workstream L evidence: run every controlled / transplanted case with the binary,
compare each bundle with its oracle (accept.py) and write evidence/terrain-mods-l/cases.json.

    python collect.py <ras-preprocess.exe>
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from accept import compare  # noqa: E402

K = Path(r"a local work folder")
L = Path(r"a local work folder")
WORK = Path(r"a local work folder")
OUT = Path(__file__).resolve().parents[2] / "evidence" / "terrain-mods-l" / "cases.json"
K_CASES = ["p1", "p2", "p1t", "p2t", "p5t", "p6t", "p7t", "c0t", "c1t", "c2t", "c3t", "c4t", "i_chan", "i_levee",
           "j_bend_flat", "j_bend_full", "j_bend_sym", "i_ell", "i_multi2", "be_multi"]
L_CASES = ["l1b", "l1bt", "l2", "l2t", "l3t", "t_elc", "t_safb", "t_ve", "t_upgu"] + [
    f"t_{m}_r{r}t" for m in ("elc", "safb", "ve", "upgu") for r in range(3)]


def summarize(acc: dict) -> dict:
    out = {}
    for area, r in acc.items():
        s = {}
        for k, v in r.items():
            if "rows" in v:
                s[k] = {"rows": v["rows"], "differ": v["rows_differ"], "max_abs": v["max_abs_same_count"],
                        "max_ulp": v["max_ulp_same_count"], "max_curve_diff": v["max_curve_diff"]}
            else:
                s[k] = {"elements": v.get("elements"), "differ": v.get("differ"), "max_abs": v.get("max_abs"),
                        "max_ulp": v.get("max_ulp")}
        out[area] = s
    return out


def main():
    exe = sys.argv[1]
    WORK.mkdir(parents=True, exist_ok=True)
    res = {}
    for root, cases in ((K, K_CASES), (L, L_CASES)):
        for c in cases:
            oracle = next((root / c / "src").glob("*.oracle.hdf"))
            bundle = WORK / c
            if bundle.exists():
                shutil.rmtree(bundle)
            rep = WORK / f"{c}.json"
            p = subprocess.run([exe, "all", str(oracle), "--compare", "--out", str(bundle), "--report", str(rep),
                                "--threads", "8", "--sort", "introsort"], capture_output=True, text=True)
            if p.returncode != 0:
                res[c] = {"error": p.stderr[-500:]}
                continue
            res[c] = {"oracle": str(oracle), "datasets": summarize(compare(oracle, bundle)),
                      "seconds": json.loads(rep.read_text())["total_seconds"]}
            shutil.rmtree(bundle)
            print(c, "done", flush=True)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
