"""Inventory 2D geometry HDFs of FEMA eBFE/BLE models for workstream G.

Reads each geometry HDF (read-only) and reports, per 2D flow area: cells, active cells,
faces, face profile point statistics (mean/max, count of faces above the 1,000-point
long-face threshold), tolerance and roughness flags, classification groups, and the
referenced terrain and land-cover layers with their raster sizes. A terrain HDF whose
groups mention "modification" is flagged, because the Rust engine refuses it.

    python scripts/ebfe_inventory.py <g##.hdf> [<g##.hdf> ...] [--json out.json]

No HEC-RAS process is started and nothing is written next to the inputs.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np

LONG_FACE_POINTS = 1000


def _s(v):
    if isinstance(v, bytes):
        return v.decode(errors="replace")
    if isinstance(v, np.ndarray):
        return [_s(x) for x in v.tolist()]
    if isinstance(v, np.generic):
        return v.item()
    return v


def resolve(base: Path, ref: str) -> Path:
    ref = ref.replace("\\", "/")
    p = Path(ref)
    return p if p.is_absolute() else (base / ref).resolve()


def terrain_info(terrain_hdf: Path) -> dict:
    info: dict = {"path": str(terrain_hdf), "exists": terrain_hdf.exists()}
    if not terrain_hdf.exists():
        return info
    info["size_mb"] = round(terrain_hdf.stat().st_size / 1e6, 2)
    with h5py.File(terrain_hdf, "r") as t:
        info["root_attrs"] = {k: _s(v) for k, v in t.attrs.items()}
        names: list[str] = []
        t.visit(names.append)
        info["has_modifications"] = any("modification" in n.lower() for n in names)
        info["has_stitch_tin"] = "Terrain/Stitch TIN Points" in t
        srcs = []
        g = t.get("Terrain")
        if g is not None:
            for name, sub in g.items():
                if not isinstance(sub, h5py.Group):
                    continue
                a = {k: _s(v) for k, v in sub.attrs.items()}
                f = a.get("File")
                if f is None:
                    continue
                tif = resolve(terrain_hdf.parent, f)
                levels = [k for k in sub.keys()]
                srcs.append({
                    "name": name, "file": f, "priority": a.get("Priority"),
                    "exists": tif.exists(),
                    "size_mb": round(tif.stat().st_size / 1e6, 2) if tif.exists() else None,
                    "children": levels[:12],
                })
        info["sources"] = srcs
        info["modification_paths"] = [n for n in names if "modification" in n.lower()][:20]
    return info


def area_info(g: h5py.Group) -> dict:
    a = {k: _s(v) for k, v in g.attrs.items()}
    out: dict = {"attributes": {k: v for k, v in a.items() if not isinstance(v, list) or len(v) < 20}}
    out["cells_total"] = int(g["Cells Center Coordinate"].shape[0])
    if "Cells Volume Elevation Info" in g:
        ci = g["Cells Volume Elevation Info"][:]
        out["cells_active"] = int(np.sum(ci[:, 1] > 0))
        out["cell_table_rows"] = int(g["Cells Volume Elevation Values"].shape[0])
    if "Faces Cell Indexes" in g:
        out["faces"] = int(g["Faces Cell Indexes"].shape[0])
    if "FacePoints Coordinate" in g:
        out["face_points"] = int(g["FacePoints Coordinate"].shape[0])
    if "Faces Profile Info" in g:
        pc = g["Faces Profile Info"][:, 1]
        out["profile_points_total"] = int(pc.sum())
        out["profile_points_mean"] = round(float(pc.mean()), 2) if pc.size else 0.0
        out["profile_points_max"] = int(pc.max()) if pc.size else 0
        out["long_faces_gt_1000"] = int(np.sum(pc > LONG_FACE_POINTS))
    if "Faces NormalUnitVector and Length" in g:
        lens = g["Faces NormalUnitVector and Length"][:, 2]
        out["face_length_mean"] = round(float(lens.mean()), 3)
        out["face_length_max"] = round(float(lens.max()), 3)
    if "Faces Area Elevation Info" in g:
        out["face_table_rows"] = int(g["Faces Area Elevation Values"].shape[0])
    out["classification_groups"] = [k for k in g.keys() if isinstance(g[k], h5py.Group)]
    out["has_property_tables"] = "Cells Volume Elevation Info" in g
    return out


def inventory(geom: Path) -> dict:
    rec: dict = {"geometry_hdf": str(geom), "size_mb": round(geom.stat().st_size / 1e6, 2)}
    with h5py.File(geom, "r") as f:
        rec["file_version"] = _s(f.attrs.get("File Version", b""))
        rec["units"] = _s(f.attrs.get("Units System", b""))
        geo = f.get("Geometry")
        rec["geometry_attrs"] = {k: _s(v) for k, v in geo.attrs.items()} if geo is not None else {}
        areas = {}
        if "Geometry/2D Flow Areas" in f:
            for name, g in f["Geometry/2D Flow Areas"].items():
                if isinstance(g, h5py.Group) and "Cells Center Coordinate" in g:
                    areas[name] = area_info(g)
        rec["areas"] = areas
        # Layer associations are stored as geometry attributes in 6.x/7.x.
        ga = rec["geometry_attrs"]
        terr = ga.get("Terrain Filename") or ga.get("Terrain File")
        lc = ga.get("Land Cover Filename")
        rec["terrain_ref"] = terr
        rec["land_cover_ref"] = lc
        rec["infiltration_ref"] = ga.get("Infiltration Filename")
    base = geom.parent
    if rec.get("terrain_ref"):
        rec["terrain"] = terrain_info(resolve(base, rec["terrain_ref"]))
    if rec.get("land_cover_ref"):
        p = resolve(base, rec["land_cover_ref"])
        rec["land_cover"] = {"path": str(p), "exists": p.exists()}
        if p.exists():
            tifs = list(p.parent.glob(p.stem + "*.tif"))
            rec["land_cover"]["tifs"] = [{"name": t.name, "size_mb": round(t.stat().st_size / 1e6, 2)} for t in tifs]
    rec["total_cells"] = sum(a["cells_total"] for a in rec["areas"].values())
    rec["total_faces"] = sum(a.get("faces", 0) for a in rec["areas"].values())
    return rec


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("geometry", nargs="+", type=Path)
    ap.add_argument("--json", type=Path)
    args = ap.parse_args()
    out = []
    for g in args.geometry:
        try:
            r = inventory(g)
        except Exception as e:  # report and continue
            r = {"geometry_hdf": str(g), "error": repr(e)}
        out.append(r)
        if "error" in r:
            print(f"{g}: ERROR {r['error']}")
            continue
        print(f"{g}  {r['file_version']}  units={r['units']}  size={r['size_mb']} MB  terrain={r.get('terrain_ref')}  lc={r.get('land_cover_ref')}")
        for n, a in r["areas"].items():
            flags = {k: a["attributes"].get(k) for k in ("Composite LC", "Multiple Face Mann n", "Face Profile Tolerance")}
            print(f"   area {n!r}: cells={a['cells_total']} active={a.get('cells_active')} faces={a.get('faces')} "
                  f"prof mean/max={a.get('profile_points_mean')}/{a.get('profile_points_max')} long={a.get('long_faces_gt_1000')} "
                  f"flen max={a.get('face_length_max')} groups={a['classification_groups']} {flags}")
        t = r.get("terrain")
        if t:
            print(f"   terrain {t.get('size_mb')} MB mods={t.get('has_modifications')} stitch={t.get('has_stitch_tin')} "
                  f"sources={[(s['name'], s['size_mb'], s['exists']) for s in t.get('sources', [])]}")
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(out, indent=2, default=str) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
