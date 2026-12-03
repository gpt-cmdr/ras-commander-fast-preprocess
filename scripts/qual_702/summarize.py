"""Condense the workstream U case records into Markdown tables for the report.

    python summarize.py [ids...] > summary.md
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

EV = Path(__file__).resolve().parent / "evidence"


def fmt(v) -> str:
    if v is None:
        return "—"
    if isinstance(v, float):
        return f"{v:.3g}"
    return str(v)


def table_diffs(cmp: dict) -> list[str]:
    out = []
    for area, r in cmp["areas"].items():
        if "status" in r:
            out.append(f"{area}: {r['status']}")
            continue
        for k, v in r.items():
            if v.get("status") == "bitwise":
                continue
            m = v.get("max_abs", v.get("max_abs_same_count"))
            if isinstance(m, list):
                m = max(m) if m else None
            out.append(f"{area}/{k}: {v.get('status')} rows {v.get('rows_differ')}/{v.get('rows', '?')}"
                       f" max|Δ| {fmt(m)} ulp {fmt(v.get('max_ulp', v.get('max_ulp_same_count')))}"
                       f" first {v.get('first_rows', [])[:5]}")
    for o in cmp.get("other_geometry_differ", []):
        out.append(f"Geometry/{o['dataset']}: {o.get('status')} rows {o.get('rows_differ')}")
    return out


def count_2d(cmp: dict) -> tuple[int, int]:
    n = b = 0
    for r in cmp["areas"].values():
        if "status" in r:
            continue
        for k, v in r.items():
            if k.endswith("(per row)"):
                continue
            n += 1
            b += v.get("status") == "bitwise"
    return b, n


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    ids = sys.argv[1:] or sorted(p.stem for p in EV.glob("*.json") if not p.stem.startswith("install"))
    print("| Case | 7.0.2 runs | vs 7.0.1 oracle: 2D datasets bitwise | 7.0.2 repeats identical | Rust vs 7.0.2 (bundle datasets bitwise) | File Version in → out |")
    print("|---|---|---|---|---|---|")
    details = []
    for cid in ids:
        p = EV / f"{cid}.json"
        if not p.exists():
            continue
        r = json.loads(p.read_text())
        runs = {k: v for k, v in r.items() if k.startswith("native-7.0.2-")}
        cmpr = r.get("compare", {})
        vs = cmpr.get("native_702_vs_701", {})
        cells = []
        for key, c in vs.items():
            b, n = count_2d(c)
            cells.append(f"{key}: {b}/{n}")
        reps = cmpr.get("native_702_repeats", {})
        rep = ", ".join(f"{k}: {'yes' if v['all_2d_bitwise'] else 'no (' + str(len(v['differing_datasets'])) + ')'}"
                        for k, v in reps.items()) or "—"
        rust = r.get("rust-r1", {})
        if rust.get("bundle_datasets"):
            nd = rust["bundle_datasets"]
            rs = f"{nd - len(rust['bundle_differs_vs_702'])}/{nd}"
        else:
            rs = f"rc {rust.get('rc')}" if rust else "—"
        fv = "; ".join(f"{k[13:]}: {v['input_attrs']['File Version']} → {v['output_attrs']['File Version']}"
                       for k, v in runs.items() if v.get("ok"))
        print(f"| {cid} | {len(runs)} | {'; '.join(cells) or '—'} | {rep} | {rs} | {fv} |")
        d = [f"### {cid}"]
        for k, v in runs.items():
            d.append(f"- {k}: ok={v.get('ok')} wall {v.get('wall_s')} s, install {v.get('install')}, "
                     f"stage lines {len(v.get('stage_lines', []))}")
        for key, c in vs.items():
            diffs = table_diffs(c)
            d.append(f"- **{key}**: {'all 2D datasets bitwise' if c['all_2d_bitwise'] and not c['other_geometry_differ'] else ''}")
            d += [f"  - {x}" for x in diffs[:40]]
        for key, c in reps.items():
            diffs = table_diffs(c)
            d.append(f"- repeat {key}: {'bitwise' if not diffs else ''}")
            d += [f"  - {x}" for x in diffs[:40]]
        if "native_701_repeat" in cmpr:
            diffs = table_diffs(cmpr["native_701_repeat"])
            d.append(f"- 7.0.1 oracle repeat: {'bitwise' if not diffs else ''}")
            d += [f"  - {x}" for x in diffs[:20]]
        if rust:
            d.append(f"- Rust rc {rust.get('rc')}, {rust.get('wall_s')} s; vs 7.0.2 differs: "
                     f"{json.dumps(rust.get('bundle_differs_vs_702'))}; vs 7.0.1 differs: "
                     f"{json.dumps(rust.get('bundle_differs_vs_701'))}")
            acc = rust.get("accept_vs_702", {})
            for area, ar in acc.items():
                for k, v in ar.items():
                    if v.get("rows_differ") or v.get("differ"):
                        d.append(f"  - accept {area}/{k}: {json.dumps({kk: v[kk] for kk in v if kk != 'first'})}")
            if rust.get("rc"):
                d.append(f"  - stderr: {rust.get('stderr_tail', '')[-600:]}")
        if "fresh_pc702_vs_pc701" in cmpr:
            diffs = table_diffs(cmpr["fresh_pc702_vs_pc701"])
            d.append(f"- fresh plan-compute 7.0.2 vs 7.0.1 pristine: {'bitwise' if not diffs else ''}")
            d += [f"  - {x}" for x in diffs[:30]]
        fr = r.get("fresh")
        if fr:
            for m in ("delivered", "text"):
                x = fr.get(m, {})
                d.append(f"- fresh ({m}): success {x.get('success')}, {x.get('seconds')} s, File Version "
                         f"in {(x.get('input_attrs') or {}).get('File Version')} → out "
                         f"{(x.get('output_attrs') or {}).get('File Version')}, error {x.get('error')}")
            d.append(f"- TCU before {fr.get('tcu_before')}, accept {fr.get('tcu_accept')}, after {fr.get('tcu_after')}")
        details.append("\n".join(d))
    print()
    print("\n\n".join(details))


if __name__ == "__main__":
    main()
