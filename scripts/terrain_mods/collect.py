"""Consolidate controlled-case and fixture summaries for the repository evidence."""
import json, os
from pathlib import Path

root = Path(r"a local work folder")
out = {}
for d in sorted((root / "cases").iterdir()):
    c = d.name
    if c.startswith("_") or c == "be_stress" or not d.is_dir():
        continue
    rec = {}
    if (d / "spec.json").exists():
        s = json.loads((d / "spec.json").read_text())
        rec["base"] = s["base"]
        rec["register_rasmap"] = s.get("register_rasmap", True)
        rec["forms"] = [[m["kind"], m.get("mode"), m["name"]] for m in s["mods"]]
    if (d / "oracle.json").exists():
        o = json.loads((d / "oracle.json").read_text())
        rec["native_oracle"] = {k: o[k] for k in ("wall_s", "file_version", "sha256")}
    if (d / "diff.json").exists():
        rec["native_changes_vs_base"] = {a: {k: v["differ"] for k, v in r.items()}
                                         for a, r in json.loads((d / "diff.json").read_text())["areas"].items()}
    out[c] = rec
(root / "evidence" / "controlled-cases.json").write_text(json.dumps(out, indent=1))

fx = {}
for n in ("bald-eagle", "cummins10m", "tickfaw", "cummins1m"):
    r = json.loads((root / "evidence" / f"fixture-{n}.json").read_text())
    a = r["areas"][0]
    p = a["parity"]
    fx[n] = {"units": r["units"], "sort": r.get("sort"), "faces": a["faces"], "cells": a["cells"],
             "s1_bitwise": p["stage1"]["bitwise_faces_all"],
             "facepoints_bitwise": p["stage1"]["facepoints_elevation_bitwise"],
             "s2_bitwise": p["stage2_cell_n"]["bitwise"], "s3_bitwise": p["stage3"]["faces_bitwise"],
             "s4_bitwise_cells": p["stage4"]["volume_all"]["bitwise_cells"],
             "s4_max_ulp": p["stage4"]["volume_all"]["max_ulp"], "total_seconds": round(r["total_seconds"], 2)}
(root / "evidence" / "original-fixtures.json").write_text(json.dumps(fx, indent=1))
print(len(out), "cases")
