"""Transplant real terrain-modification layers onto a controlled base project (workstream L).

The layers of a real terrain HDF (as RAS Mapper authored them) are copied group for group (the
datasets keep their native storage), restricted to the features inside a window, translated so
the window centre lands on the base mesh centre, and shifted in elevation so that the layer's
median elevation matches the base terrain's median cell minimum elevation. Native 7.0.1 oracles
on the result test real feature shapes on a mesh small enough to recompute in seconds.

    python transplant.py <case> <base> <src_terrain.hdf> <window_w> <window_h> [layer ...]

The window is the `window_w` x `window_h` rectangle holding the most features of the listed
layers (all layers when none are listed). Then run `mkcase.py oracle <case>`.
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mkcase import K_ROOT, Local, case_dir, log  # noqa: E402

# Muncie g02 mesh centre and its densely meshed core.
CENTRE = (408300.0, 1803000.0)


def feature_boxes(g):
    """Per feature [minx, miny, maxx, maxy] and its point slice, for polygon/polyline layers."""
    kind = "Polyline" if "Polyline Info" in g else ("Polygon" if "Polygon Info" in g else None)
    if kind is None:
        if "Circles" in g:
            c = g["Circles"][()]
            r = np.maximum(c[:, 2], c[:, 3])
            return "Circle", np.stack([c[:, 0] - r, c[:, 1] - r, c[:, 0] + r, c[:, 1] + r], 1)
        return None, None
    info = g[f"{kind} Info"][()]
    pts = g[f"{kind} Points"][()]
    out = []
    for s, n, _, _ in info:
        p = pts[s:s + n, :2]
        out.append([p[:, 0].min(), p[:, 1].min(), p[:, 0].max(), p[:, 1].max()])
    return kind, np.array(out)


def best_window(boxes, w, h, rank=0):
    """The densest `w` x `h` window, or with `rank` > 0 the rank-th densest whose centre is at
    least half a window from every denser pick."""
    cx = (boxes[:, 0] + boxes[:, 2]) / 2
    cy = (boxes[:, 1] + boxes[:, 3]) / 2
    cands = []
    for x0 in np.quantile(cx, np.linspace(0, 1, 60)):
        for y0 in np.quantile(cy, np.linspace(0, 1, 60)):
            inside = (boxes[:, 0] >= x0 - w / 2) & (boxes[:, 2] <= x0 + w / 2) & (boxes[:, 1] >= y0 - h / 2) & (boxes[:, 3] <= y0 + h / 2)
            cands.append((int(inside.sum()), float(x0), float(y0)))
    cands.sort(key=lambda c: -c[0])
    picks = []
    for c in cands:
        if all(abs(c[1] - p[1]) >= w / 2 or abs(c[2] - p[2]) >= h / 2 for p in picks):
            picks.append(c)
            if len(picks) > rank:
                break
    c = picks[min(rank, len(picks) - 1)]
    return (c[1], c[2]), c[0]


def subset_layer(src, dst, keep, dx, dy, dz):
    """Copy layer group `src` into `dst` keeping feature rows `keep`, translated and shifted."""
    for k, v in src.attrs.items():
        dst.attrs[k] = v
    kind = "Polyline" if "Polyline Info" in src else ("Polygon" if "Polygon Info" in src else None)

    def put(name, data, like):
        d = dst.create_dataset(name, data=data, chunks=True if data.size else None,
                               compression="gzip" if data.size else None,
                               maxshape=(None,) + data.shape[1:] if not data.size else None)
        for k, v in like.attrs.items():
            d.attrs[k] = v

    if kind is None:  # Circle
        c = src["Circles"][()][keep].copy()
        c[:, 0] += dx
        c[:, 1] += dy
        put("Circles", c, src["Circles"])
        at = src["Attributes"][()][keep].copy()
        if "Elevation Value" in at.dtype.names:
            at["Elevation Value"] += np.float32(dz)
        put("Attributes", at, src["Attributes"])
        return
    info = src[f"{kind} Info"][()]
    parts = src[f"{kind} Parts"][()]
    pts = src[f"{kind} Points"][()]
    at = src["Attributes"][()]
    pinfo = src["Profile Info"][()] if "Profile Info" in src else None
    pvals = src["Profile Values"][()] if "Profile Values" in src else None
    n_info, n_parts, n_pts, n_pinfo, n_pvals = [], [], [], [], []
    for k in keep:
        s, n, ps, pn = info[k]
        n_info.append([len(n_pts), n, len(n_parts), pn])
        n_parts.extend(parts[ps:ps + pn].tolist())
        p = pts[s:s + n].copy()
        p[:, 0] += dx
        p[:, 1] += dy
        n_pts.extend(p.tolist())
        if pinfo is not None and k < len(pinfo):
            q0, qn = pinfo[k]
            v = pvals[q0:q0 + qn].copy()
            v[:, 1] += np.float32(dz)
            n_pinfo.append([len(n_pvals), qn])
            n_pvals.extend(v.tolist())
    at = at[keep].copy()
    if "Elevation Value" in at.dtype.names:
        # Constant polygon values move with the terrain; 0 placeholders of boundary-elevation
        # polygons too (they are unused there).
        at["Elevation Value"] += np.float32(dz)
    put("Attributes", at, src["Attributes"])
    put(f"{kind} Info", np.array(n_info, "<i4").reshape(-1, 4), src[f"{kind} Info"])
    put(f"{kind} Parts", np.array(n_parts, "<i4").reshape(-1, 2), src[f"{kind} Parts"])
    put(f"{kind} Points", np.array(n_pts, pts.dtype).reshape(-1, pts.shape[1]), src[f"{kind} Points"])
    if pinfo is not None:
        put("Profile Info", np.array(n_pinfo, "<i4").reshape(-1, 2), src["Profile Info"])
        put("Profile Values", np.array(n_pvals, "<f4").reshape(-1, 2), src["Profile Values"])
    if "Control Points" in src:
        cs = src["Control Points"]
        cg = dst.create_group("Control Points")
        for k, v in cs.attrs.items():
            cg.attrs[k] = v
        P = cs["Points"][()]
        A = cs["Attributes"][()]
        if P.size:
            # Keep the control points inside the window (with a margin).
            fx = np.array([p[0] for p in n_pts]) - dx
            fy = np.array([p[1] for p in n_pts]) - dy
            m = 500.0
            sel = (P[:, 0] >= fx.min() - m) & (P[:, 0] <= fx.max() + m) & (P[:, 1] >= fy.min() - m) & (P[:, 1] <= fy.max() + m)
            P = P[sel].copy()
            A = A[sel].copy()
            P[:, 0] += dx
            P[:, 1] += dy
            if P.shape[1] > 2:
                P[:, 2] += dz
            if "Elevation" in A.dtype.names:
                A["Elevation"] += np.float32(dz)
        cg.create_dataset("Attributes", data=A, chunks=True if A.size else None, compression="gzip" if A.size else None)
        d = cg.create_dataset("Points", data=P, chunks=True if P.size else None, compression="gzip" if P.size else None)
        for k, v in cs["Points"].attrs.items():
            d.attrs[k] = v


def layer_median_z(g, keep):
    zs = []
    if "Profile Values" in g and "Profile Info" in g:
        pi = g["Profile Info"][()]
        pv = g["Profile Values"][()]
        for k in keep:
            if k < len(pi):
                zs.extend(pv[pi[k][0]:pi[k][0] + pi[k][1], 1].tolist())
    if "Attributes" in g and "Elevation Value" in (g["Attributes"].dtype.names or ()):
        ev = g["Attributes"][()]["Elevation Value"][keep]
        zs.extend([v for v in ev.tolist() if v != 0.0])
    if "Control Points" in g and g["Control Points/Points"].shape[0]:
        a = g["Control Points/Attributes"][()]
        if "Elevation" in a.dtype.names:
            zs.extend(a["Elevation"].tolist()[:5000])
    zs = [z for z in zs if np.isfinite(z)]
    return float(np.median(zs)) if zs else None


RANK = int(__import__("os").environ.get("TRANSPLANT_RANK", "0"))


def main():
    case, base, src_path = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    w, h = float(sys.argv[4]), float(sys.argv[5])
    only = set(sys.argv[6:])
    d = case_dir(case)
    if d.exists():
        raise SystemExit(f"{d} exists")
    shutil.copytree(K_ROOT / "base" / base, d / "src")
    local = Local(base)
    target_z = float(np.nanmedian(local.z))
    spec = {"base": base, "geom": "Muncie.g02", "terrain": "Terrain/Terrain.hdf", "transplant": str(src_path),
            "window": [w, h], "layers": []}
    with h5py.File(src_path, "r") as fs, h5py.File(d / "src" / spec["terrain"], "a") as ft:
        if "Modifications" in ft:
            del ft["Modifications"]
        root = ft.create_group("Modifications")
        mods = fs["Modifications"]
        names = [n for n in mods if not only or n in only]
        per = {}
        for n in names:
            kind, boxes = feature_boxes(mods[n])
            if boxes is None:
                continue
            per[n] = boxes
        # Each layer's own densest window is centred on the mesh (layers overlap as they may).
        count = 0
        for n, boxes in per.items():
            (wx, wy), c = best_window(boxes, w, h, RANK)
            dx, dy = CENTRE[0] - wx, CENTRE[1] - wy
            keep = np.nonzero((boxes[:, 0] >= wx - w / 2) & (boxes[:, 2] <= wx + w / 2) & (boxes[:, 1] >= wy - h / 2) & (boxes[:, 3] <= wy + h / 2))[0]
            if not len(keep):
                continue
            mz = layer_median_z(mods[n], keep)
            dz = (target_z - mz) if mz is not None else 0.0
            subset_layer(mods[n], root.create_group(n), keep, dx, dy, dz)
            spec["layers"].append({"name": n, "features": int(len(keep)), "dz": round(dz, 3), "offset": [dx, dy]})
            count += len(keep)
            log(case, f"layer {n}: {len(keep)} features, dz {dz:.2f}, offset ({dx:.1f}, {dy:.1f})")
    (d / "spec.json").write_text(json.dumps(spec, indent=1))
    log(case, f"{count} features transplanted")


if __name__ == "__main__":
    main()
