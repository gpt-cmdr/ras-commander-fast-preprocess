"""Stage a HEC-RAS 2D model and its preprocessor inputs on a local disk for benchmarking.

Copies a geometry HDF and every file the preprocessor (native or Rust) reads for it:

* `Terrain Filename` -> `Terrain.hdf` and each source raster named by its `Terrain/<src>`
  `File` attribute (plus same-stem `.vrt`, `.tif.aux.xml`, `.ovr`, `.prj` siblings);
* every other `* Filename` attribute of `/Geometry` and its 2D areas (land cover, infiltration,
  soils, percent impervious, ...), each layer HDF's same-stem `.tif`, and its
  `Virtual Dependencies` (recursively, relative to that layer HDF);
* a legacy raster reference (HEC-RAS 5.0 `.\\Land Cover\\LandCover.tif`) together with its
  same-stem `.hdf`, which native 7.0.1 resolves;
* the project's `.rasmap` layers of terrain / land-cover / soil / infiltration types, the
  `.rasmap` itself, and the plain-text project files beside the geometry (`.prj`, `.g##`,
  `.p##`, `.u##`), when present.

Relative layout is preserved under ``<dest>`` (relative to the common ancestor of every
resolved file), so the HDF's relative references stay valid. Originals are only read.

Large files (>= 64 MiB) are copied with ``robocopy /J`` (unbuffered), so the staged copy is
*not* left in the Windows file cache: the first run after staging is a cold-cache run. Hashes
are computed with unbuffered reads for the same reason. A file whose size and SHA-256 already
match the manifest is not copied again.

    python scripts/stage_local.py <g.hdf> <dest_dir> [--fallback DIR ...] [--hash sha256|size]
        [--extra FILE ...] [--dry-run]

``--fallback DIR`` resolves a reference that is missing beside the model against DIR instead
(same relative path), e.g. a terrain kept in another fixture folder. The manifest
(``<dest>/stage-manifest.json``) records source, destination, size, SHA-256, copy seconds and the
volume (drive letter, local or network) of each side.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import mmap
import os
import re
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parent))
from io_probe import FILE_FLAG_NO_BUFFERING, FILE_FLAG_SEQUENTIAL_SCAN, SECTOR, _open, _read_at, k32  # noqa: E402

LARGE = 64 << 20
RASTER_EXT = {".tif", ".tiff", ".vrt", ".img"}
LAYER_TYPES = re.compile(r"terrain|landcover|soil|infiltration|impervious|sediment|porosity|classification", re.I)
TEXT_EXT = re.compile(r"\.(prj|rasmap|g\d\d|p\d\d|u\d\d)$", re.I)


def drive_kind(p: Path) -> str:
    drive = p.resolve().drive or str(p)[:2]
    t = ctypes.windll.kernel32.GetDriveTypeW(drive + "\\")
    return {2: "removable", 3: "local", 4: "network", 5: "cdrom", 6: "ramdisk"}.get(t, f"type{t}")


def resolve_ref(base: Path, ref: str) -> Path:
    r = ref.strip().replace("\\", "/")
    p = Path(r)
    if p.is_absolute():
        return p
    out = base
    for c in r.split("/"):
        if c in ("", "."):
            continue
        out = out.parent if c == ".." else out / c
    return out


def text(v) -> str | None:
    if isinstance(v, bytes):
        return v.decode("utf-8", "replace")
    if isinstance(v, str):
        return v
    try:
        if getattr(v, "dtype", None) is not None and v.dtype.kind in "SU" and v.shape == ():
            return text(v[()])
    except Exception:
        pass
    return None


def texts(v) -> list[str]:
    t = text(v)
    if t is not None:
        return [t]
    try:
        if getattr(v, "dtype", None) is not None and v.dtype.kind in "SUO":
            return [x for x in (text(e) for e in v.ravel()) if x]
    except Exception:
        pass
    return []


class Resolver:
    def __init__(self, fallbacks: list[Path], model_dir: Path):
        self.files: dict[Path, str] = {}
        self.missing: list[dict] = []
        self.fallbacks = fallbacks
        self.model_dir = model_dir
        self.seen_hdf: set[Path] = set()

    def find(self, base: Path, ref: str) -> Path | None:
        p = resolve_ref(base, ref)
        if p.exists():
            return p
        try:
            rel = p.relative_to(self.model_dir)
        except ValueError:
            rel = None
        for fb in self.fallbacks:
            q = (fb / rel) if rel is not None else resolve_ref(fb, ref)
            if q.exists():
                return q
        self.missing.append({"base": str(base), "ref": ref, "resolved": str(p)})
        return None

    def add(self, p: Path, why: str) -> None:
        p = p.resolve()
        if p in self.files or not p.exists():
            return
        self.files[p] = why
        for sib in (p.with_suffix(".vrt"), Path(str(p) + ".aux.xml"), Path(str(p) + ".ovr"), p.with_suffix(".prj")):
            if sib.exists() and sib.resolve() not in self.files and sib != p:
                self.files[sib.resolve()] = f"sibling of {p.name}"
        if p.suffix.lower() == ".hdf":
            self.layer_hdf(p, why)
        elif p.suffix.lower() in RASTER_EXT:
            h = p.with_suffix(".hdf")
            if h.exists():
                self.add(h, f"same-stem HDF of {p.name} (legacy raster reference)")

    def layer_hdf(self, p: Path, why: str) -> None:
        if p in self.seen_hdf:
            return
        self.seen_hdf.add(p)
        tif = p.with_suffix(".tif")
        if tif.exists():
            self.add(tif, f"raster of {p.name}")
        try:
            f = h5py.File(p, "r")
        except OSError as e:
            self.missing.append({"base": str(p), "ref": "<open>", "error": str(e)})
            return
        with f:
            for ref in texts(f.attrs.get("Virtual Dependencies")) if "Virtual Dependencies" in f.attrs else []:
                q = self.find(p.parent, ref)
                if q:
                    self.add(q, f"virtual dependency of {p.name}")
            if "Terrain" in f and isinstance(f["Terrain"], h5py.Group):
                for name, g in f["Terrain"].items():
                    if isinstance(g, h5py.Group) and "File" in g.attrs:
                        q = self.find(p.parent, text(g.attrs["File"]) or "")
                        if q:
                            self.add(q, f"terrain source {name} of {p.name}")


def geometry_refs(g_hdf: Path) -> list[str]:
    refs: list[str] = []
    with h5py.File(g_hdf, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Group):
                for k, v in obj.attrs.items():
                    if k.endswith("Filename"):
                        refs.extend(texts(v))
        if "Geometry" in f:
            for k, v in f["Geometry"].attrs.items():
                if k.endswith("Filename"):
                    refs.extend(texts(v))
            f["Geometry"].visititems(visit)
    return sorted({r for r in refs if r.strip()})


def rasmap_refs(rasmap: Path) -> list[str]:
    try:
        root = ET.parse(rasmap).getroot()
    except ET.ParseError:
        return []
    out = []
    for el in root.iter("Layer"):
        t, fn = el.get("Type", ""), el.get("Filename")
        if fn and LAYER_TYPES.search(t) and Path(fn.replace("\\", "/")).suffix.lower() in RASTER_EXT | {".hdf"}:
            out.append(fn)
    return out


def sha256_unbuffered(p: Path) -> str:
    h = hashlib.sha256()
    size = p.stat().st_size
    req = 8 << 20
    mm = mmap.mmap(-1, req)
    buf = (ctypes.c_char * req).from_buffer(mm)
    fh = _open(p, FILE_FLAG_NO_BUFFERING | FILE_FLAG_SEQUENTIAL_SCAN)
    try:
        off = 0
        while off < size:
            got = _read_at(fh, buf, off, req)
            if got == 0:
                break
            take = min(got, size - off)
            h.update(memoryview(mm)[:take])
            off += got
    finally:
        k32.CloseHandle(fh)
        del buf
        mm.close()
    return h.hexdigest()


def copy(src: Path, dst: Path) -> float:
    dst.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    if src.stat().st_size >= LARGE and os.name == "nt":
        if src.name != dst.name:
            raise ValueError("robocopy keeps names")
        r = subprocess.run(["robocopy", str(src.parent), str(dst.parent), src.name, "/J", "/COPY:DAT",
                            "/R:1", "/W:1", "/NP", "/NJH", "/NJS", "/IS", "/IT"], capture_output=True, text=True)
        if r.returncode >= 8:
            raise RuntimeError(f"robocopy {src} failed rc={r.returncode}: {r.stdout[-800:]}")
    else:
        shutil.copy2(src, dst)
    return time.perf_counter() - t0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("geometry", type=Path, nargs="+", help="geometry HDF(s) of one model folder")
    ap.add_argument("dest", type=Path)
    ap.add_argument("--fallback", type=Path, action="append", default=[])
    ap.add_argument("--extra", type=Path, action="append", default=[])
    ap.add_argument("--hash", choices=["sha256", "size"], default="sha256")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    geoms = [g.resolve() for g in a.geometry]
    model_dir = geoms[0].parent
    res = Resolver([f.resolve() for f in a.fallback], model_dir)
    for g in geoms:
        res.files[g] = "geometry HDF"
        for ref in geometry_refs(g):
            q = res.find(g.parent, ref)
            if q:
                res.add(q, f"{g.name} attribute reference {ref}")
    for f in sorted(model_dir.iterdir()):
        if f.is_file() and TEXT_EXT.search(f.name):
            res.files.setdefault(f.resolve(), "project text file")
            if f.suffix.lower() == ".rasmap":
                for ref in rasmap_refs(f):
                    q = res.find(model_dir, ref)
                    if q:
                        res.add(q, f".rasmap layer {ref}")
    for e in a.extra:
        res.add(e, "--extra")

    # Destination layout: files under the model folder keep their path; fallback files keep the
    # path relative to their fallback root (so the model's relative references resolve).
    def in_fallback(p: Path) -> Path | None:
        for r in res.fallbacks:
            try:
                return p.relative_to(r)
            except ValueError:
                continue
        return None

    direct = [p for p in res.files if in_fallback(p) is None or p.is_relative_to(model_dir)]
    common = Path(os.path.commonpath([str(model_dir), *map(str, direct)]))
    model_rel = model_dir.relative_to(common)

    def rel_of(p: Path) -> Path:
        if p.is_relative_to(common) and (in_fallback(p) is None or p.is_relative_to(model_dir)):
            return p.relative_to(common)
        return model_rel / in_fallback(p)

    dest = a.dest.resolve()
    if any(dest == p or dest in p.parents for p in [model_dir, *res.fallbacks]):
        raise SystemExit("destination must not be inside a source folder")
    man_path = dest / "stage-manifest.json"
    old = {}
    if man_path.exists():
        old = {e["dest"]: e for e in json.loads(man_path.read_text(encoding="utf-8"))["files"]}
    entries = []
    for src, why in sorted(res.files.items()):
        dst = dest / rel_of(src)
        e = {"source": str(src), "dest": str(dst), "why": why, "size": src.stat().st_size,
             "source_volume": f"{src.drive} {drive_kind(src)}", "dest_volume": f"{dst.drive} {drive_kind(dest)}"}
        if a.dry_run:
            entries.append(e)
            print(f"{e['size'] / 2**20:10.1f} MiB  {src}  ->  {dst}   ({why})")
            continue
        prev = old.get(str(dst))
        if prev and dst.exists() and dst.stat().st_size == e["size"] and prev.get("sha256"):
            e.update({k: prev[k] for k in ("sha256", "copy_s") if k in prev}, reused=True)
            entries.append(e)
            continue
        e["copy_s"] = round(copy(src, dst), 3)
        if dst.stat().st_size != e["size"]:
            raise SystemExit(f"size mismatch after copy: {dst}")
        if a.hash == "sha256":
            t0 = time.perf_counter()
            hs, hd = sha256_unbuffered(src), sha256_unbuffered(dst)
            e["hash_s"] = round(time.perf_counter() - t0, 3)
            if hs != hd:
                raise SystemExit(f"SHA-256 mismatch: {src} vs {dst}")
            e["sha256"] = hd
        entries.append(e)
        print(f"copied {e['size'] / 2**20:10.1f} MiB in {e['copy_s']:7.2f} s  {dst}", flush=True)
    rep = {"schema": "ras-preprocess-stage-local/v1", "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
           "geometry": [str(dest / rel_of(g)) for g in geoms], "dest": str(dest),
           "dest_volume": f"{dest.drive} {drive_kind(dest)}", "hash": a.hash,
           "total_bytes": sum(e["size"] for e in entries), "files": entries, "missing": res.missing}
    if not a.dry_run:
        dest.mkdir(parents=True, exist_ok=True)
        man_path.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    for m in res.missing:
        print("MISSING", m, file=sys.stderr)
    print(f"{len(entries)} files, {rep['total_bytes'] / 2**30:.2f} GiB -> {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
