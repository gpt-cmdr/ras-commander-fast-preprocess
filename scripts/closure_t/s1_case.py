"""Workstream T, item S-1: a controlled case for the override sub-raster of the Multiple Face
Mann n raster pass.

Base: the J case `be-g09-clcmfn` (Bald Eagle g09, Multiple Face Mann n and Composite LC on; its
land cover layer has the `Main Channel` classification polygon). Its 10 ft land cover pixels
take the 1-unit sub-raster branch. This case replaces the layer TIFF by a nearest-neighbour
resample at CELL ft (default 120), same class IDs, CRS, 256 x 256 tiling and deflate, so the
pixels take the 100 x 100 branch and a sub-raster refinement, if native makes one, moves class
boundaries by up to a pixel. The sidecar HDF (raster map and classification polygons) is kept.
The native run goes through RAS Commander:

  RasMap.recompute_property_tables (7.0.1) on the pristine geometry HDF -> <out>/...oracle.hdf

    python s1_case.py <work_dir> [cell_ft]
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np
import rasterio
from rasterio.enums import Resampling

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT, require_local  # noqa: E402
from ras_commander import RasMap, RasUtils

SRC = ORACLE_ROOT / "be-g09-clcmfn"  # read only; FAST_PREPROCESS_ORACLE_ROOT
VERSION = "7.0.1"


def main() -> None:
    work = require_local(Path(sys.argv[1]), "work_dir")  # HEC-RAS runs in <work_dir>/proj
    cell = float(sys.argv[2]) if len(sys.argv) > 2 else 120.0
    proj = work / "proj"
    if proj.exists():
        shutil.rmtree(proj)
    keep = {"BaldEagleDamBrk.prj", "BaldEagleDamBrk.g09", "BaldEagleDamBrk.rasmap", "BaldEagleDamBrk.p03",
            "BaldEagleDamBrk.u07", "BaldEagleDamBrk.dss", "BaldEagleDamBrk.x09"}
    proj.mkdir(parents=True)
    for item in (SRC / "src").iterdir():
        if RasUtils.is_windows_reserved_name(item.name):
            continue
        if item.is_dir():
            if item.name in {"Terrain", "Land Classification", "Soils Data", "Precipitation", "GISData", "NLD"}:
                shutil.copytree(item, proj / item.name, ignore=RasUtils.ignore_windows_reserved)
        elif item.name in keep or not item.name.startswith("BaldEagleDamBrk."):
            shutil.copy2(item, proj / item.name)
    shutil.copy2(SRC / "pristine" / "BaldEagleDamBrk.g09.hdf", proj / "BaldEagleDamBrk.g09.hdf")

    tif = proj / "Land Classification" / "LandCover.tif"
    with rasterio.open(SRC / "src" / "Land Classification" / "LandCover.tif") as r:
        prof = r.profile.copy()
        scale = cell / r.res[0]
        w, h = int(np.ceil(r.width / scale)), int(np.ceil(r.height / scale))
        data = r.read(1, out_shape=(h, w), resampling=Resampling.nearest)
        t = r.transform
        prof.update(width=w, height=h, transform=rasterio.Affine(cell, 0, t.c, 0, -cell, t.f))
    tif.unlink()
    with rasterio.open(tif, "w", **prof) as d:
        d.write(data, 1)

    g_hdf = proj / "BaldEagleDamBrk.g09.hdf"
    RasMap.recompute_property_tables(proj / "BaldEagleDamBrk.prj", proj / "BaldEagleDamBrk.g09", hecras_version=VERSION)
    oracle = proj / f"BaldEagleDamBrk.g09.lc{int(cell)}.oracle.hdf"
    shutil.copy2(g_hdf, oracle)
    with h5py.File(oracle, "r") as f:
        rec = {"cell_ft": cell, "tif_shape": [h, w], "oracle": str(oracle), "file_version": str(f.attrs.get("File Version"))}
    (work / f"s1_case_{int(cell)}.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
