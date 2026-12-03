"""Summarize the D-4 (Composite LC stale mask) hydraulic impact from ``solver_full_rust.py`` runs.

Reads ``evidence/solver-d4-composite-impact-701.json`` and the saved per-variant result arrays
(``--save-results``), and writes ``evidence/d4-composite-impact-summary-701.json`` with, for
each corrected variant against its native-compatible baseline: max and time-series WSE, depth
and face-velocity differences (max, mean, cells/faces above thresholds), and the volume
accounting, including infiltration derived as gross rain minus the reported precipitation
excess.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
EV = REPO / "evidence" / "solver-d4-composite-impact-701.json"
# Moved from a local work folder on 2026-11-28 (read only).
RES = Path(r"a local work folder")
OUT = REPO / "evidence" / "d4-composite-impact-summary-701.json"
CASE = "bald-eagle-clc"


def diff_stats(a: np.ndarray, b: np.ndarray, thresholds: tuple[float, ...]) -> dict:
    a, b = a.astype(np.float64), b.astype(np.float64)
    d = np.where(np.isnan(a) | np.isnan(b), 0.0, b - a)
    ad = np.abs(d)
    out = {"shape": list(a.shape), "bitwise_equal": bool(a.tobytes() == b.tobytes()),
           "values_differing": int((ad > 0).sum()), "max_abs": float(ad.max()),
           "mean_abs_over_all": float(ad.mean()), "max_increase": float(d.max()), "max_decrease": float(d.min())}
    if a.ndim == 1:
        out.update({f"elements_over_{t}": int((ad > t).sum()) for t in thresholds})
    else:
        per = ad.max(axis=0)
        out.update({f"elements_with_any_step_over_{t}": int((per > t).sum()) for t in thresholds})
    return out


def volume(rec: dict) -> dict:
    va = rec["volume_accounting"]
    top = va.get(".", {})
    area = va.get("Volume Accounting 2D/BaldEagleCr", {})
    out = {k: top.get(k) for k in ("Error", "Error Percent", "Precipitation Excess (acre feet)",
                                   "Precipitation Excess (inches)", "Total Boundary Flux of Water In",
                                   "Total Boundary Flux of Water Out", "Volume Starting", "Volume Ending")}
    p = rec.get("precipitation")
    ex_af, ex_in = area.get("Precip Excess (acre feet)"), area.get("Precip Excess (inches)")
    if p and ex_af and ex_in:
        area_ac = ex_af * 12.0 / ex_in
        gross = p["total_in"] / 12.0 * area_ac
        out.update({"area_acres_from_excess_ratio": area_ac, "gross_rain_acre_feet": gross,
                    "infiltration_acre_feet": gross - ex_af, "infiltration_inches": p["total_in"] - ex_in})
    return out


def main() -> None:
    ev = json.loads(EV.read_text(encoding="utf-8"))["cases"][CASE]
    load = lambda v: dict(np.load(RES / f"{CASE}.{v.replace('+', '_')}.npz"))
    summary = {"case": CASE, "source": str(EV.relative_to(REPO)), "comparisons": {}}
    for base, other in (("baseline", "rust"), ("baseline", "corrected"), ("baseline+rain", "corrected+rain")):
        if base not in ev or other not in ev:
            continue
        a, b = load(base), load(other)
        comp = {
            "max_wse_ft": diff_stats(a["max_wse_ts"], b["max_wse_ts"], (0.001, 0.01, 0.1)),
            "max_depth_ft": diff_stats(a["max_depth_ts"], b["max_depth_ts"], (0.001, 0.01, 0.1)),
            "max_abs_face_velocity_fps": diff_stats(a["max_abs_face_velocity_ts"], b["max_abs_face_velocity_ts"], (0.01, 0.1, 1.0)),
            "ts_wse_ft": diff_stats(a["ts_wse"], b["ts_wse"], (0.001, 0.01, 0.1)),
            "ts_depth_ft": diff_stats(a["ts_depth"], b["ts_depth"], (0.001, 0.01, 0.1)),
            "ts_face_velocity_fps": diff_stats(a["ts_face_velocity"], b["ts_face_velocity"], (0.01, 0.1, 1.0)),
            "volume_base": volume(ev[base]), "volume_other": volume(ev[other]),
            "messages_equal": ev[other].get("stable_messages_equal_baseline"),
            "message_diff": ev[other].get("message_diff"),
        }
        vb, vo = comp["volume_base"], comp["volume_other"]
        if "infiltration_acre_feet" in vb and "infiltration_acre_feet" in vo:
            comp["infiltration_change_acre_feet"] = vo["infiltration_acre_feet"] - vb["infiltration_acre_feet"]
            comp["infiltration_change_percent"] = 100.0 * comp["infiltration_change_acre_feet"] / vb["infiltration_acre_feet"]
        summary["comparisons"][f"{other} vs {base}"] = comp
    OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2)[:8000])


if __name__ == "__main__":
    main()
