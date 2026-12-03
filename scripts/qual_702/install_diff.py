"""List files that differ between the HEC-RAS 7.0.1 and 7.0.2 installs (SHA-256, size, file version).

    python install_diff.py [out.json]
"""
import hashlib
import json
import sys
from pathlib import Path

A = Path(r"C:\Program Files (x86)\HEC\HEC-RAS\7.0.1")
B = Path(r"C:\Program Files (x86)\HEC\HEC-RAS\7.0.2")


def sha(p: Path) -> str:
    with p.open("rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()


def files(root: Path) -> dict:
    return {str(p.relative_to(root)): p for p in root.rglob("*") if p.is_file()}


fa, fb = files(A), files(B)
out = {"only_701": sorted(set(fa) - set(fb)), "only_702": sorted(set(fb) - set(fa)), "same": 0, "differ": []}
for k in sorted(set(fa) & set(fb)):
    ha, hb = sha(fa[k]), sha(fb[k])
    if ha == hb:
        out["same"] += 1
    else:
        out["differ"].append({"file": k, "size_701": fa[k].stat().st_size, "size_702": fb[k].stat().st_size,
                              "sha_701": ha[:16], "sha_702": hb[:16]})
s = json.dumps(out, indent=1)
if len(sys.argv) > 1:
    Path(sys.argv[1]).write_text(s)
print(f"same {out['same']}, differ {len(out['differ'])}, only 7.0.1 {len(out['only_701'])}, only 7.0.2 {len(out['only_702'])}")
for d in out["differ"]:
    if d["file"].lower().endswith((".dll", ".exe")) and "\\" not in d["file"]:
        print(f"  {d['file']:40s} {d['size_701']:>10} {d['size_702']:>10}")
print("only 7.0.2:", out["only_702"][:20])
print("only 7.0.1:", out["only_701"][:20])
