"""Native 7.0.1 Mapper oracle for a real model copy (workstream L).

    python real_oracle.py <project_dir> <geom_text_name> <pristine_geom_hdf> <out_oracle_hdf>
        [--drop-mods] [--keep-layers a,b,...]

Copies the pristine geometry HDF over `<geom>.hdf`, optionally rewrites the terrain HDF's
`/Modifications` (all removed, or only the listed layers kept; the original is backed up once
as `<terrain>.orig.hdf`), runs `RasMap.recompute_property_tables` (RAS Commander) and copies the
result to `out_oracle_hdf` when it is a complete 7.0.1 oracle. Prints a JSON record.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import shutil
import sys
import time
from pathlib import Path

import h5py


def terrain_of(geom_hdf: Path) -> Path:
    with h5py.File(geom_hdf, "r") as f:
        ref = f["Geometry"].attrs["Terrain Filename"]
    ref = ref.decode() if isinstance(ref, bytes) else str(ref)
    return (geom_hdf.parent / ref.replace("\\", "/")).resolve()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("project")
    ap.add_argument("geom")
    ap.add_argument("pristine")
    ap.add_argument("out")
    ap.add_argument("--drop-mods", action="store_true")
    ap.add_argument("--keep-layers", default=None)
    ap.add_argument("--legacy-invalidate", action="store_true",
                    help="invalidate a 5.x/6.x geometry HDF's stale tables first "
                         "(GeomPreprocessor.invalidate_legacy_geometry_hdf_preprocessor_cache)")
    a = ap.parse_args()
    proj = Path(a.project)
    g_text = proj / a.geom
    g_hdf = proj / f"{a.geom}.hdf"
    shutil.copy2(a.pristine, g_hdf)
    if a.legacy_invalidate:
        from ras_commander.geom.GeomPreprocessor import GeomPreprocessor
        with h5py.File(g_hdf, "r") as f:
            fv0 = f.attrs["File Version"]
        fv0 = fv0.decode() if isinstance(fv0, bytes) else str(fv0)
        bak = g_hdf.with_name(g_hdf.name + ".legacy-recovery.bak.hdf")
        if bak.exists():
            bak.unlink()
        removed = GeomPreprocessor.invalidate_legacy_geometry_hdf_preprocessor_cache(
            g_hdf, expected_file_version=fv0, acknowledge_legacy_recovery=True, backup_path=bak)
        bak.unlink()
        print(json.dumps({"invalidated": len(removed), "from_version": fv0}))
    terrain = terrain_of(g_hdf)
    orig = terrain.with_suffix(".orig.hdf")
    rec = {"project": str(proj), "geom": a.geom, "terrain": str(terrain)}
    if a.drop_mods or a.keep_layers is not None:
        if not orig.exists():
            shutil.copy2(terrain, orig)
        shutil.copy2(orig, terrain)
        keep = set(a.keep_layers.split(",")) if a.keep_layers else set()
        with h5py.File(terrain, "a") as f:
            m = f.get("Modifications")
            if m is not None:
                for n in list(m.keys()):
                    if n not in keep:
                        del m[n]
        rec["kept_layers"] = sorted(keep)
    elif orig.exists():
        shutil.copy2(orig, terrain)
    from ras_commander import RasMap

    lines: list[str] = []

    class H(logging.Handler):
        def emit(self, r):
            lines.extend(r.getMessage().splitlines())

    lg = logging.getLogger("ras_commander._landcover_native")
    lg.addHandler(H())
    prj = proj / (a.geom.rsplit(".", 1)[0] + ".prj")
    import os
    import subprocess
    from unittest.mock import patch

    real_run = subprocess.run
    limit = int(os.environ.get("REAL_ORACLE_TIMEOUT", "1800"))

    def run_with_timeout(*args, **kw):
        # RAS Commander's native recompute uses a 1,800 s child timeout; large models on a
        # loaded host need longer (as in scripts/validation_sweep.py).
        if kw.get("timeout") == 1800:
            kw["timeout"] = limit
        return real_run(*args, **kw)

    t0 = time.perf_counter()
    try:
        with patch.object(subprocess, "run", run_with_timeout):
            RasMap.recompute_property_tables(prj, g_text, hecras_version="7.0.1")
        rec["ok"] = True
    except Exception as e:  # noqa: BLE001
        rec["ok"] = False
        rec["error"] = repr(e)[:2000]
    rec["wall_s"] = round(time.perf_counter() - t0, 1)
    with h5py.File(g_hdf, "r") as f:
        fv = f.attrs.get("File Version")
    rec["file_version"] = fv.decode() if isinstance(fv, bytes) else str(fv)
    rec["stage_lines"] = [ln for ln in lines if "sec" in ln][:40]
    if rec["ok"] and rec["file_version"].startswith("HEC-RAS 7.0.1"):
        shutil.copy2(g_hdf, a.out)
        rec["oracle"] = a.out
        rec["sha256"] = hashlib.sha256(Path(a.out).read_bytes()).hexdigest()
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    sys.exit(main())
