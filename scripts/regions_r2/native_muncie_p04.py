r"""Native HEC-RAS reference for Muncie p04 roughness regions (workstream R2).

Extracts the HEC-RAS example project Muncie with ``RasExamples.extract_project`` into a local
work folder, runs ``GeomPreprocessor.run_geometry_preprocessor("04")`` (geometry g04) on the
requested HEC-RAS version, and keeps the geometry HDF as ``Muncie.g04.<version>.hdf``. A second
copy is preprocessed again for a repeat. The work folder must be on a local disk.

Usage:
    python scripts/regions_r2/native_muncie_p04.py a local work folder --version 7.0.2
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_roots import require_local  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work", type=Path)
    ap.add_argument("--version", default="7.0.2")
    ap.add_argument("--runs", type=int, default=2)
    a = ap.parse_args()
    from ras_commander import GeomPreprocessor, RasExamples, init_ras_project

    work = require_local(a.work, "Muncie work folder")
    work.mkdir(parents=True, exist_ok=True)
    recs = []
    for k in range(1, a.runs + 1):
        proj = Path(RasExamples.extract_project("Muncie", output_path=work / f"run{k}"))
        ras = init_ras_project(proj, a.version)
        t0 = time.perf_counter()
        res = GeomPreprocessor.run_geometry_preprocessor("04", ras_object=ras, max_wait=3600)
        rec = {"run": k, "project": str(proj), "version": a.version, "success": bool(res),
               "seconds": round(time.perf_counter() - t0, 1),
               **{f: getattr(res, f, None) for f in ("error", "error_count", "return_code", "timed_out")}}
        g = proj / "Muncie.g04.hdf"
        out = work / f"Muncie.g04.{a.version}.run{k}.hdf"
        shutil.copy2(g, out)
        rec["hdf"] = str(out)
        recs.append(rec)
        print(json.dumps(rec, default=str), flush=True)
    (work / "native_runs.json").write_text(json.dumps(recs, indent=1, default=str))


if __name__ == "__main__":
    main()
