"""Stage 2 family arrays (`--compare` stage2_families) for every validation case oracle.
python famcheck.py <exe> <out.json> [oracle.hdf ...]"""
import json, subprocess, sys
from pathlib import Path
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT  # FAST_PREPROCESS_ORACLE_ROOT

exe, out = sys.argv[1], Path(sys.argv[2])
if len(sys.argv) > 3:
    oracles = [Path(p) for p in sys.argv[3:]]
else:
    root = ORACLE_ROOT
    oracles = sorted(p for p in root.glob("*/src/*.oracle*.hdf") if "ebfe-upgu3" not in str(p) and "lwi-" not in str(p))
res = {}
for o in oracles:
    p = subprocess.run([exe, "all", str(o), "--compare", "--threads", "8"], capture_output=True, text=True)
    key = f"{o.parent.parent.name}/{o.name}"
    if p.returncode != 0:
        res[key] = {"error": p.stderr[-400:]}
        print(key, "ERROR", p.stderr[-200:].strip(), flush=True)
        continue
    d = json.loads(p.stdout[p.stdout.index("{"):])
    summ = {}
    for a in d["areas"]:
        fams = a["parity"].get("stage2_families", {})
        for fam, v in fams.items():
            if not isinstance(v, dict):
                continue
            for k, r in v.items():
                if not isinstance(r, dict):
                    continue
                if "bitwise" in r:
                    summ[f"{a['area']}/{fam}/{k}"] = f"{r['bitwise']}/{r['values']}"
                elif "equal" in r and "compared" in r:
                    summ[f"{a['area']}/{fam}/{k}"] = f"{r['equal']}/{r['compared']}"
                elif "equal" in r:
                    summ[f"{a['area']}/{fam}/{k}"] = f"properties equal={r['equal']}"
                elif r.get("native") == "absent":
                    summ[f"{a['area']}/{fam}/{k}"] = "native absent"
        cn = a["parity"]["stage2_cell_n"]
        summ[f"{a['area']}/cell_n"] = f"{cn.get('bitwise')}/{cn.get('values')}"
    res[key] = summ
    bad = {k: v for k, v in summ.items() if "/" in v and v.split("/")[0] != v.split("/")[1]}
    print(key, "families bitwise" if not bad else bad, flush=True)
out.write_text(json.dumps(res, indent=1))
