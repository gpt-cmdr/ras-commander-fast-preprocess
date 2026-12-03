"""Summarise workstream G native runs, Rust parity and Rust benchmarks into evidence JSON.

    python scripts/ebfe_summarize.py <model> --native <ws>/native-runs.jsonl
        --rust <rust_out_dir> [--inventory inv.json] --out evidence/ebfe/<model>.json
        [--rust-bench DIR ...] [--markdown speed.md]

``--rust-bench`` adds further ``ebfe_rust.py bench`` output folders (``bench.jsonl``), each
summarised under ``rust_bench_sets[<binary label>]`` (workstream H: baseline and optimized
builds on staged local copies). ``--markdown`` writes a speed table: native one-worker stage
times against Rust per stage at each thread count, the terrain open and the geometry read
separately, and the one-process ``all`` run end to end.

Medians are taken over uncontended measurements when at least three exist, otherwise over
all measurements, and the record says which. Native one-worker stage medians are the
speed-up reference (as in docs/stage-profiling.md).
"""

from __future__ import annotations

import argparse
import json
import statistics
from pathlib import Path


def med(xs):
    xs = [x for x in xs if x is not None]
    return round(statistics.median(xs), 3) if xs else None


def pick(recs):
    clean = [r for r in recs if not r.get("contended")]
    return (clean, "uncontended") if len(clean) >= 3 else (recs, "all (contended included)")


def native_summary(path: Path) -> dict:
    rows = [json.loads(l) for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]
    prep = [r for r in rows if r.get("step") == "prep"]
    runs = [r for r in rows if r.get("step") == "run"]
    out: dict = {"prep": [{k: v for k, v in p.items() if k != "load"} | {"load": {k: v for k, v in p.get("load", {}).items() if k != "top_other_before"}} for p in prep]}
    groups: dict = {}
    for r in runs:
        groups.setdefault(str(r["worker_limit"]), []).append(r)
    out["by_worker_limit"] = {}
    for w, rs in groups.items():
        sel, basis = pick(rs)
        out["by_worker_limit"][w] = {
            "runs": len(rs), "median_basis": basis,
            "wall_s": med([r["wall_s"] for r in sel]),
            "startup_teardown_s": med([r["startup_teardown_s"] for r in sel]),
            "total_2d_s": med([r["total_2d_s"] for r in sel]),
            "stages_s": {k: med([r["stages_s"].get(k) for r in sel]) for k in ("stage1", "stage2", "stage3", "stage4", "other")},
            "per_run": [{"label": r["label"], "input": r.get("input"), "wall_s": r["wall_s"], "total_2d_s": r["total_2d_s"],
                         "stages_s": r["stages_s"], "contended": r["contended"],
                         "other_load_cpus": r["load"]["other_load_cpus"], "host_busy_mean_pct": r["load"]["host_busy_mean_pct"],
                         "other_hec_processes_seen": r["load"]["other_hec_processes_seen"],
                         "own_cpu_s": r["load"]["own_cpu_s"],
                         "equal_to_first_recorded_run": r.get("equal_to_first_run"),
                         "differs_from_first_recorded_run": {a: d for a, d in (r.get("differs_from_first_run") or {}).items() if d},
                         "result_sha256": r["result_sha256"]} for r in rs],
        }
    hashes = [json.dumps(r["datasets"], sort_keys=True) for r in runs]
    out["all_recorded_runs_dataset_identical"] = len(set(hashes)) <= 1 if hashes else None
    return out


def rust_bench(path: Path) -> dict:
    rows = [json.loads(l) for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]
    res: dict = {}
    for r in rows:
        if r.get("stage") == "stage3" or r.get("rc") != 0:
            continue
        res.setdefault(r["stage"], {}).setdefault(str(r["threads"]), []).append(r)
    out: dict = {}
    for st, by in res.items():
        out[st] = {}
        for t, rs in sorted(by.items(), key=lambda kv: int(kv[0])):
            sel, basis = pick(rs)
            out[st][t] = {"n": len(rs), "median_basis": basis,
                          "loop_s": med([r.get("loop_s") for r in sel]),
                          "loop_min_s": round(min(r.get("loop_s") for r in rs if r.get("loop_s") is not None), 3),
                          "terrain_open_min_s": (round(min(r["terrain_open_s"] for r in rs if r.get("terrain_open_s") is not None), 3)
                                                 if any(r.get("terrain_open_s") is not None for r in rs) else None),
                          "other_load_at_min": next(r["load"]["other_load_cpus"] for r in rs
                                                    if r.get("loop_s") == min(x.get("loop_s") for x in rs if x.get("loop_s") is not None)),
                          "terrain_open_s": med([r.get("terrain_open_s") for r in sel]),
                          "geometry_read_s": med([r.get("geometry_read_s") for r in sel]),
                          "stages_s": ({k: med([r.get("stages_s", {}).get(k) for r in sel])
                                        for k in sorted({k for r in sel for k in r.get("stages_s", {})})}
                                       if any(r.get("stages_s") for r in sel) else None),
                          "input_volume": sorted({r.get("input_volume") for r in rs if r.get("input_volume")}),
                          "binary": sorted({r.get("binary") for r in rs if r.get("binary")}),
                          "own_cpu_s": med([r["load"].get("own_cpu_s") for r in sel]),
                          "process_wall_s": med([r["wall_s"] for r in sel]),
                          "contended_runs": sum(1 for r in rs if r.get("contended")),
                          "other_load_cpus": [r["load"]["other_load_cpus"] for r in rs]}
    s3 = [r for r in rows if r.get("stage") == "stage3" and r.get("rc") == 0]
    if s3:
        per = {}
        for r in s3:
            try:
                d = json.loads(r["stdout"].strip().splitlines()[-1])
            except Exception:
                continue
            for a in d.get("areas", []):
                per.setdefault("serial", []).append(a.get("serial_min_s") or a.get("serial_s"))
                for p in a.get("parallel", []):
                    per.setdefault(str(p["threads"]), []).append(p["min_s"])
        out["stage3"] = {"raw": [r["stdout"][-3000:] for r in s3[:1]],
                         "median_of_min_s": {k: med(v) for k, v in per.items()},
                         "contended_runs": sum(1 for r in s3 if r.get("contended")),
                         "other_load_cpus": [r["load"]["other_load_cpus"] for r in s3]}
    return out


def fmt(x, nd=2):
    return "—" if x is None else f"{x:.{nd}f}"


def speed_markdown(model: str, ev: dict) -> str:
    """Native one-worker stage medians against Rust per stage and thread count."""
    nat = (ev.get("native", {}).get("by_worker_limit", {}).get("1") or {})
    ns = nat.get("stages_s", {})
    sets = ev.get("rust_bench_sets", {})
    lines = [f"### {model}", ""]
    if nat:
        lines.append(f"Native 7.0.1, one worker ({nat.get('runs')} runs, {nat.get('median_basis')}): "
                     f"wall {fmt(nat.get('wall_s'))} s, 2D pass {fmt(nat.get('total_2d_s'))} s.")
        lines.append("")
    for label, b in sets.items():
        threads = sorted({int(t) for st in b.values() if isinstance(st, dict) for t in st if t.isdigit()})
        vols = sorted({v for st in b.values() if isinstance(st, dict) for t in st.values() if isinstance(t, dict)
                       for v in t.get("input_volume", [])})
        lines.append(f"**{label}** (inputs on {', '.join(vols) or '?'}), seconds, median per cell "
                     f"(n = runs; c = contended runs):")
        lines.append("")
        lines.append("| Stage | Native | " + " | ".join(f"{t} thr" for t in threads) + " |")
        lines.append("|---|---:|" + "---:|" * len(threads))

        def cell(st, t, key):
            r = b.get(st, {}).get(str(t))
            if not r or r.get(key) is None:
                return "—"
            return f"{r[key]:.2f} (n={r['n']}{', c=' + str(r['contended_runs']) if r['contended_runs'] else ''})"

        rows = [("Stage 1 loop", "stage1", "loop_s", ns.get("stage1")),
                ("Stage 1 terrain open", "stage1", "terrain_open_s", None),
                ("Stage 1 geometry read", "stage1", "geometry_read_s", None),
                ("Stage 1 process wall", "stage1", "process_wall_s", None),
                ("Stage 2 (native-compatible), total", "stage2-native", "loop_s", ns.get("stage2")),
                ("Stage 2 (corrected), total", "stage2-default", "loop_s", None),
                ("Stage 4 loop", "stage4", "loop_s", ns.get("stage4")),
                ("Stage 4 terrain open", "stage4", "terrain_open_s", None),
                ("Stage 4 geometry read", "stage4", "geometry_read_s", None),
                ("Stage 4 process wall", "stage4", "process_wall_s", None),
                ("`all` end to end (process wall)", "all", "process_wall_s", nat.get("wall_s"))]
        for name, st, key, native in rows:
            if st not in b:
                continue
            lines.append(f"| {name} | {fmt(native)} | " + " | ".join(cell(st, t, key) for t in threads) + " |")
        if "all" in b:
            keys = ["geometry_read", "terrain_open", "stage1", "stage2", "stage3", "stage4", "write"]
            for k in keys:
                vals = []
                for t in threads:
                    r = b["all"].get(str(t)) or {}
                    vals.append(fmt((r.get("stages_s") or {}).get(k)))
                nat_k = ns.get(k) if k.startswith("stage") else None
                lines.append(f"| `all`: {k.replace('_', ' ')} | {fmt(nat_k)} | " + " | ".join(vals) + " |")
        s3 = b.get("stage3", {}).get("median_of_min_s") if isinstance(b.get("stage3"), dict) else None
        if s3:
            lines.append(f"| Stage 3 (dump, min of 3 per run) | {fmt(ns.get('stage3'))} | "
                         + " | ".join(fmt(s3.get(str(t)) if t > 1 else s3.get("serial")) for t in threads) + " |")
        lines.append("")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model")
    ap.add_argument("--native", type=Path)
    ap.add_argument("--rust", type=Path)
    ap.add_argument("--inventory", type=Path)
    ap.add_argument("--extra", type=Path, nargs="*", default=[])
    ap.add_argument("--rust-bench", type=Path, nargs="*", default=[], help="more bench output folders")
    ap.add_argument("--markdown", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    ev: dict = {"schema": "ras-preprocess-ebfe-g/v1", "model": a.model}
    if a.inventory and a.inventory.exists():
        ev["inventory"] = json.loads(a.inventory.read_text(encoding="utf-8"))
    if a.native and a.native.exists():
        ev["native"] = native_summary(a.native)
    if a.rust:
        p = a.rust / "parity.json"
        if p.exists():
            ev["parity"] = json.loads(p.read_text(encoding="utf-8"))
        b = a.rust / "bench.jsonl"
        if b.exists():
            ev["rust_bench"] = rust_bench(b)
    for x in a.extra:
        ev.setdefault("extra", {})[x.name] = json.loads(x.read_text(encoding="utf-8"))
    for d in a.rust_bench:
        b = d / "bench.jsonl"
        if not b.exists():
            continue
        rows = [json.loads(l) for l in b.read_text(encoding="utf-8").splitlines() if l.strip()]
        label = next((r.get("binary") for r in rows if r.get("binary")), d.name)
        ev.setdefault("rust_bench_sets", {})[label] = rust_bench(b)
    if a.markdown:
        a.markdown.parent.mkdir(parents=True, exist_ok=True)
        a.markdown.write_text(speed_markdown(a.model, ev), encoding="utf-8")
        print(f"wrote {a.markdown}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(ev, indent=1, default=str) + "\n", encoding="utf-8")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
