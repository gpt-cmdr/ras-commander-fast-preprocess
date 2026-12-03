"""Workstream T, item S-2: a two-area controlled case for calibration-region scope.

Bald Eagle g11 (2D areas `BaldEagleCr` and `Upper 2D Area`, 442 ft apart) gets one Manning's n
calibration region, a rectangle that covers part of both areas, with every class at 3x its base
value. HEC-RAS stores one `2D Area Name` per region, so the region is named for one area while
it also covers cells of the other. Every HEC-RAS action goes through RAS Commander:

  1. GeomLandCover.set_mannings_region_polygons / set_region_mannings_n   (geometry text)
  2. GeomPreprocessor.run_geometry_preprocessor(geometry_only=True)       (text -> geometry HDF)
  3. RasMap.recompute_property_tables (7.0.1)                              (Mapper oracle)

    python s2_case.py <work_dir>        writes <work_dir>/proj and the two oracles
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import h5py
import pandas as pd
from shapely.geometry import Polygon

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT, require_local  # noqa: E402
from ras_commander import RasMap, RasPrj, RasUtils, init_ras_project
from ras_commander.geom import GeomLandCover
from ras_commander.geom.GeomPreprocessor import GeomPreprocessor

SRC = ORACLE_ROOT / "be-g11"  # read only; FAST_PREPROCESS_ORACLE_ROOT
VERSION = "7.0.1"
REGION = "Span Both n"
# Centre on the 442 ft gap between the two areas (nearest points 2004844, 323598 / 2004789, 323160).
CX, CY, HALF = 2004817.0, 323378.0, 2500.0


def main() -> None:
    work = require_local(Path(sys.argv[1]), "work_dir")  # HEC-RAS runs in <work_dir>/proj
    proj = work / "proj"
    if proj.exists():
        shutil.rmtree(proj)
    shutil.copytree(SRC / "src", proj, ignore=RasUtils.ignore_windows_reserved)
    g_text = proj / "BaldEagleDamBrk.g11"
    g_hdf = proj / "BaldEagleDamBrk.g11.hdf"
    for extra in proj.glob("BaldEagleDamBrk.g11.*.hdf"):
        extra.unlink()  # earlier oracles, not inputs
    shutil.copy2(SRC / "delivered" / "BaldEagleDamBrk.g11.hdf", g_hdf)

    ring = [(CX - HALF, CY - HALF), (CX - HALF, CY + HALF), (CX + HALF, CY + HALF), (CX + HALF, CY - HALF)]
    GeomLandCover.set_mannings_region_polygons(g_text, pd.DataFrame({"Name": [REGION], "geometry": [Polygon(ring)]}))
    reg = GeomLandCover.get_region_mannings_n(g_text)
    reg = reg[reg["Region Name"] == REGION].copy()
    reg["MainChannel"] = (reg["MainChannel"].astype(float) * 3.0).round(4)
    GeomLandCover.set_region_mannings_n(g_text, reg)

    ras = RasPrj()
    init_ras_project(proj, VERSION, ras_object=ras, hide_intro=True)
    res = GeomPreprocessor.run_geometry_preprocessor("18", ras_object=ras, max_wait=1800)
    pc = work / "BaldEagleDamBrk.g11.pc.hdf"
    shutil.copy2(g_hdf, pc)
    RasMap.recompute_property_tables(proj / "BaldEagleDamBrk.prj", g_text, hecras_version=VERSION, ras_object=ras)
    mapper = work / "BaldEagleDamBrk.g11.mapper.hdf"
    shutil.copy2(g_hdf, mapper)

    rec = {"preprocessor_success": bool(getattr(res, "success", None)), "region": REGION, "ring": ring}
    with h5py.File(mapper, "r") as f:
        g = f["Geometry/Land Cover (Manning's n)"]
        rec["attributes"] = [[x.decode() if isinstance(x, bytes) else x for x in r] for r in g["Attributes"][:].tolist()]
        rec["file_version"] = str(f.attrs.get("File Version"))
        if "Internal Cells" in g:
            ic = g["Internal Cells"][:]
            rec["internal_cells"] = int(len(ic))
    (work / "s2_case.json").write_text(json.dumps(rec, indent=2, default=str))
    print(json.dumps(rec, indent=2, default=str))


if __name__ == "__main__":
    main()
