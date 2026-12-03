r"""Workstream U: HEC-RAS 7.0.2 qualification of the 2D geometry preprocessor.

Does native HEC-RAS 7.0.2 preprocessing write the same geometry HDF tables as native 7.0.1 on
the qualified models, and does the Rust engine (built to reproduce 7.0.1) also match 7.0.2?

Every HEC-RAS action goes through RAS Commander (``RasMap.recompute_property_tables``,
``GeomPreprocessor.invalidate_legacy_geometry_hdf_preprocessor_cache``,
``GeomPreprocessor.run_geometry_preprocessor``, ``RasTcu``). ``Ras.exe`` and ``RasProcess.exe``
are never called directly. Each native run happens in a fresh Python process.

The 7.0.1 oracles (``FAST_PREPROCESS_ORACLE_ROOT`` and the local workstream K/L/O and EnDMC trees)
are only read. Each case is staged to ``QUAL_ROOT\cases\<id>\proj`` (default
`a local work folder`) before HEC-RAS runs.

    python qual702.py stage   <id>...            copy the case project (no oracle HDFs)
    python qual702.py native  <id> <tag> [--version 7.0.2]
                                                 restore the 7.0.1 oracle's input HDF, Mapper
                                                 recompute -> proj\<name>.q<ver>-<tag>.hdf
    python qual702.py fresh   <id>               plan-compute geometry preprocess with 7.0.2
                                                 (delivered HDF kept, as workstream J did; and
                                                 from the text alone) -> File Version + tables
    python qual702.py compare <id>               every native 7.0.2 run vs every 7.0.1 oracle,
                                                 and the 7.0.2 runs against each other
    python qual702.py rust    <id> <tag>         ras-preprocess all on the 7.0.2 HDF, compared
                                                 with it (and with the 7.0.1 oracle)
    python qual702.py clean   <id>               delete the staged copy's bulky files
    python qual702.py list

Records: ``QUAL_ROOT\cases\<id>\*.json`` and ``scripts/qual_702/evidence/<id>.json``.
"""
from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parent
REPO = SCRIPTS.parent
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(SCRIPTS / "terrain_mods_l"))
from data_roots import ORACLE_ROOT, require_local, stage_tree  # noqa: E402

QUAL_ROOT = Path(os.environ.get("QUAL_ROOT", r"a local work folder"))
CLI = Path(os.environ.get("RAS_PREPROCESS_BIN",
                          str(QUAL_ROOT / "target" / "release" / "ras-preprocess.exe")))
EVIDENCE = HERE / "evidence"  # per-case records (this workstream writes only under scripts/qual_702)
NEW = "7.0.2"
OLD = "7.0.1"

TM_BASE = Path(r"a local work folder")
TM2 = Path(r"a local work folder")
OVL = Path(r"a local work folder")
ELC = Path(r"a local work folder")


def case(id, src, project, geom, pristine, oracles, xf=(), legacy=False, timeout=3600,
         delivered=None, plan=None, kind="real"):
    return {"id": id, "src": Path(src), "project": project, "geom": geom, "pristine": Path(pristine),
            "oracles": {k: Path(v) for k, v in oracles.items()}, "xf": list(xf), "legacy": legacy,
            "timeout": timeout, "delivered": Path(delivered) if delivered else None, "plan": plan,
            "kind": kind}


def _cases() -> dict:
    n = ORACLE_ROOT
    out = [
        case("safb", n / "usgs-safb/src", "SAFB_RAS2D", "g01", n / "usgs-safb/pristine/SAFB_RAS2D.g01.hdf",
             {"L": n / "usgs-safb/src/SAFB_RAS2D.g01.L.oracle.hdf",
              "Lt0": n / "usgs-safb/src/SAFB_RAS2D.g01.Lt0.oracle.hdf"},
             xf=["*.oracle*.hdf", "*.pc.hdf", "*.rustin.hdf", "*.tmp.hdf", "SAFB_RAS2D.g01.hdf"]),
        case("upgu3", n / "ebfe-upgu3/src", "UPGU3", "g01", n / "ebfe-upgu3/src/UPGU3.g01.delivered631.hdf",
             {"L": n / "ebfe-upgu3/src/UPGU3.g01.L.oracle.hdf"},
             xf=["*.oracle*.hdf", "*.tmp.hdf", "UPGU3.g01.hdf", "UPGU3.g01.delivered631.hdf"],
             legacy=True, timeout=7200),
        case("cummins10m", n / "ebfe-cummins10m/src", "Cummins2D", "g01",
             n / "ebfe-cummins10m/pristine/Cummins2D.g01.hdf",
             {"J": n / "ebfe-cummins10m/src/Cummins2D.g01.oracle.hdf"},
             xf=["*.oracle*.hdf", "*.pc.hdf", "*.tmp.hdf", "Cummins2D.g01.hdf"]),
        case("elc", ELC / "org", "EC_ELouisianaCoastal", "g03", ELC / "raw/EC_RAS/EC_ELouisianaCoastal.g03.hdf",
             {"A": ELC / "org/EC_ELouisianaCoastal.g03.A.oracle.hdf"},
             xf=["*.oracle*.hdf", "EC_ELouisianaCoastal.g03.hdf", "*.tmp.hdf", "*.p??.hdf"]),
        case("muncie-g02", n / "muncie-g02/src", "Muncie", "g02", n / "muncie-g02/pristine/Muncie.g02.hdf",
             {"J": n / "muncie-g02/src/Muncie.g02.oracle.hdf"},
             xf=["*.oracle*.hdf", "*.pc.hdf", "*.tmp.hdf", "Muncie.g02.hdf", "*.p??.hdf"],
             delivered=n / "muncie-g02/delivered/Muncie.g02.hdf", plan="03"),
        case("be-g09", n / "be-g09/src", "BaldEagleDamBrk", "g09", n / "be-g09/pristine/BaldEagleDamBrk.g09.hdf",
             {"J": n / "be-g09/src/BaldEagleDamBrk.g09.oracle.hdf"},
             xf=["*.oracle*.hdf", "*.pc.hdf", "*.tmp.hdf", "BaldEagleDamBrk.g09.hdf", "*.p??.hdf"],
             delivered=n / "be-g09/delivered/BaldEagleDamBrk.g09.hdf", plan="03"),
    ]
    # Workstream L controlled/transplanted cases and workstream O overlap cases (Muncie base).
    for root, prefix, extra in ((TM2, "L", {}), (OVL, "O", {"oracle2": "2"})):
        if not root.is_dir():
            continue
        for d in sorted(root.iterdir()):
            spec_p = d / "spec.json"
            if not spec_p.is_file():
                continue
            spec = json.loads(spec_p.read_text())
            g = spec["geom"]
            orc = {prefix: d / "src" / f"{g}.oracle.hdf"}
            if extra and (d / "src" / f"{g}.oracle2.hdf").is_file():
                orc[prefix + "2"] = d / "src" / f"{g}.oracle2.hdf"
            if not orc[prefix].is_file():
                continue
            out.append(case(f"{prefix.lower()}-{d.name}", d / "src", g.split(".")[0], g.split(".")[1],
                            TM_BASE / spec["base"] / f"{g}.hdf", orc,
                            xf=["*.oracle*.hdf", "*.tmp.hdf", f"{g}.hdf", "*.p??.hdf"], kind="controlled"))
    return {c["id"]: c for c in out}


CASES = _cases()


# ----------------------------------------------------------------------------- helpers

def cdir(c) -> Path:
    return QUAL_ROOT / "cases" / c["id"]


def proj(c) -> Path:
    return cdir(c) / "proj"


def name(c) -> str:
    return f"{c['project']}.{c['geom']}"


def out_hdf(c, version: str, tag: str) -> Path:
    return proj(c) / f"{name(c)}.q{version.replace('.', '')}-{tag}.hdf"


def write_json(p: Path, obj) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, default=str) + "\n", encoding="utf-8")
    os.replace(tmp, p)


def sha256(p: Path) -> str:
    with p.open("rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()


def log(c, msg: str) -> None:
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} [{c['id']}] {msg}"
    print(line, flush=True)
    cdir(c).mkdir(parents=True, exist_ok=True)
    with (cdir(c) / "log.txt").open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def root_attrs(p: Path) -> dict:
    out = {}
    with h5py.File(p, "r") as f:
        for k in ("File Type", "File Version", "Units System"):
            v = f.attrs.get(k)
            out[k] = v.decode() if isinstance(v, bytes) else (None if v is None else str(v))
        areas = f.get("Geometry/2D Flow Areas")
        out["areas"] = {}
        if areas is not None:
            for a, g in areas.items():
                if isinstance(g, h5py.Group):
                    out["areas"][a] = {"has_face_profiles": "Faces Profile Info" in g,
                                       "has_volume_tables": "Cells Volume Elevation Info" in g}
    return out


class Collector(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.extend(record.getMessage().splitlines())


def free_gb() -> float:
    return shutil.disk_usage(QUAL_ROOT if QUAL_ROOT.exists() else QUAL_ROOT.anchor).free / 1e9


# ----------------------------------------------------------------------------- stage

def stage(c) -> None:
    dst = require_local(proj(c), "qualification work tree")
    if (cdir(c) / "stage.json").exists():
        log(c, "already staged")
        return
    if free_gb() < 25:
        raise SystemExit(f"D: free {free_gb():.1f} GB < 25 GB; not staging {c['id']}")
    log(c, f"staging {c['src']} -> {dst}")
    rec = stage_tree(c["src"], dst, exclude_dirs=["rust", "Backup", "backup", "Output", ".git"],
                     exclude_files=c["xf"])
    rec["pristine"] = str(c["pristine"])
    rec["pristine_sha256"] = sha256(c["pristine"])
    rec["pristine_attrs"] = root_attrs(c["pristine"])
    rec["oracles"] = {k: {"path": str(v), "sha256": sha256(v), "attrs": root_attrs(v)} for k, v in c["oracles"].items()}
    write_json(cdir(c) / "stage.json", rec)
    log(c, f"staged {rec['bytes'] / 1e9:.2f} GB (rc {rec['robocopy_rc']})")


# ----------------------------------------------------------------------------- native

def native_child(c, tag: str, version: str, input_hdf: str | None = None) -> dict:
    """One Mapper recompute (runs in its own process). ``input_hdf`` replaces the case's pristine
    input (e.g. a fresh 7.0.2 plan-compute HDF)."""
    if input_hdf:
        c = {**c, "pristine": Path(input_hdf), "legacy": False}
    from ras_commander import RasMap
    from ras_commander.dotnet.clr_bootstrap import find_hecras_install

    p = proj(c)
    g_text = p / name(c)
    g_hdf = p / f"{name(c)}.hdf"
    prj = p / f"{c['project']}.prj"
    shutil.copy2(c["pristine"], g_hdf)
    rec: dict = {"case": c["id"], "tag": tag, "version": version, "pristine": str(c["pristine"]),
                 "install": str(find_hecras_install(version)), "input_attrs": root_attrs(g_hdf)}
    if c["legacy"]:
        from ras_commander.geom.GeomPreprocessor import GeomPreprocessor
        fv0 = rec["input_attrs"]["File Version"]
        bak = cdir(c) / "legacy-recovery.bak.hdf"
        if bak.exists():
            bak.unlink()
        removed = GeomPreprocessor.invalidate_legacy_geometry_hdf_preprocessor_cache(
            g_hdf, expected_file_version=fv0, acknowledge_legacy_recovery=True, backup_path=bak)
        bak.unlink()
        rec["legacy_invalidated"] = [str(x) for x in removed]
    real_run = subprocess.run

    def run_with_timeout(*a, **kw):
        if kw.get("timeout") == 1800:
            kw["timeout"] = c["timeout"]
        return real_run(*a, **kw)

    lg = logging.getLogger("ras_commander._landcover_native")
    col = Collector()
    lg.addHandler(col)
    t0 = time.perf_counter()
    try:
        with patch.object(subprocess, "run", run_with_timeout):
            RasMap.recompute_property_tables(prj, g_text, hecras_version=version)
        rec["ok"] = True
    except Exception as e:  # noqa: BLE001
        rec["ok"] = False
        rec["error"] = repr(e)[:3000]
    finally:
        lg.removeHandler(col)
    rec["wall_s"] = round(time.perf_counter() - t0, 1)
    rec["native_lines"] = col.lines[:400]
    rec["stage_lines"] = [ln for ln in col.lines if "sec" in ln][:60]
    rec["output_attrs"] = root_attrs(g_hdf)
    if rec["ok"]:
        out = out_hdf(c, version, tag)
        shutil.copy2(g_hdf, out)
        rec["output"] = str(out)
        rec["output_sha256"] = sha256(out)
    return rec


def native(c, tag: str, version: str, input_hdf: str | None = None) -> None:
    if not (cdir(c) / "stage.json").exists():
        stage(c)
    rec_p = cdir(c) / f"native-{version}-{tag}.json"
    log(c, f"native {version} recompute {tag}")
    extra = ["--input", input_hdf] if input_hdf else []
    r = subprocess.run([sys.executable, __file__, "_native", c["id"], tag, "--version", version, *extra],
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode != 0 or not rec_p.exists():
        write_json(rec_p.with_suffix(".error.json"), {"rc": r.returncode, "stdout": r.stdout[-6000:],
                                                     "stderr": r.stderr[-6000:]})
        log(c, f"native {tag} FAILED rc={r.returncode}")
        return
    rec = json.loads(rec_p.read_text())
    log(c, f"native {tag} ok={rec['ok']} {rec['wall_s']} s; File Version in "
           f"{rec['input_attrs']['File Version']!r} -> out {rec['output_attrs']['File Version']!r}; "
           f"{len(rec['stage_lines'])} stage lines")


# ----------------------------------------------------------------------------- fresh

def fresh(c, version: str = NEW, modes=("delivered", "text")) -> None:
    """Plan-compute geometry preprocess (``GeomPreprocessor.run_geometry_preprocessor``): delivered
    HDF kept (workstream J's path) and from the text alone. Records the File Version label and
    which plan results the launch wrote (plan files' results HDF mtimes before/after)."""
    from ras_commander import init_ras_project
    from ras_commander.RasTcu import RasTcu
    from ras_commander.geom.GeomPreprocessor import GeomPreprocessor

    if c["delivered"] is None:
        raise SystemExit(f"{c['id']}: no delivered HDF / plan configured for the fresh test")
    if not (cdir(c) / "stage.json").exists():
        stage(c)
    v = version.replace(".", "")
    rec: dict = {"case": c["id"], "version": version, "plan": c["plan"]}
    st0 = RasTcu.status(ras_version=version)
    rec["tcu_before"] = {"accepted": st0.accepted, "reason": st0.reason, "install": st0.install_dir,
                         "key": st0.registry_key}
    if st0.accepted is not True:
        st1 = RasTcu.accept(ras_version=version)
        rec["tcu_accept"] = {"accepted": st1.accepted, "reason": st1.reason,
                             "method": "RasTcu.accept (registry replication of an accepted install; no GUI)"}
    st2 = RasTcu.status(ras_version=version)
    rec["tcu_after"] = {"accepted": st2.accepted, "reason": st2.reason}
    p = proj(c)
    g_hdf = p / f"{name(c)}.hdf"
    for mode in modes:
        if g_hdf.exists():
            g_hdf.unlink()
        for f in p.glob(f"{c['project']}.c{c['geom'][1:]}"):
            f.unlink()
        if mode == "delivered":
            shutil.copy2(c["delivered"], g_hdf)
        r: dict = {"input_attrs": root_attrs(g_hdf) if g_hdf.exists() else None}
        before = {f.name: f.stat().st_mtime for f in p.glob(f"{c['project']}.p[0-9][0-9].hdf")}
        ras = init_ras_project(p, version, hide_intro=True)
        r["ras_exe"] = str(getattr(ras, "ras_exe_path", ""))
        log(c, f"fresh ({mode}) run_geometry_preprocessor plan {c['plan']} ({version})")
        t0 = time.perf_counter()
        res = GeomPreprocessor.run_geometry_preprocessor(c["plan"], ras_object=ras, max_wait=c["timeout"])
        r["seconds"] = round(time.perf_counter() - t0, 1)
        r.update({k: getattr(res, k, None) for k in ("error", "error_count", "warning_count", "first_error_line",
                                                       "return_code", "timed_out", "output_changed",
                                                       "executable_sha256")})
        r["success"] = bool(res)
        r["stdout_tail"] = (getattr(res, "stdout", "") or "")[-2000:]
        after = {f.name: f.stat().st_mtime for f in p.glob(f"{c['project']}.p[0-9][0-9].hdf")}
        r["plan_results_written"] = sorted(k for k, t in after.items() if before.get(k) != t)
        if g_hdf.exists():
            out = p / f"{name(c)}.pc{v}{'' if mode == 'delivered' else 'text'}.hdf"
            shutil.copy2(g_hdf, out)
            r["output"] = str(out)
            r["output_attrs"] = root_attrs(out)
        rec[mode] = r
        log(c, f"fresh ({mode}) success={r['success']} {r['seconds']} s File Version "
               f"{(r.get('output_attrs') or {}).get('File Version')!r}; plan results written "
               f"{r['plan_results_written']}")
    write_json(cdir(c) / ("fresh.json" if version == NEW else f"fresh-{version}.json"), rec)


# ----------------------------------------------------------------------------- compare

def _ordered(b):
    b = b.astype(np.int64)
    return np.where(b < 0, np.int64(-2**31) - b, b)


def _ulp32(a, b) -> int:
    a = np.ascontiguousarray(a, dtype=np.float32).ravel()
    b = np.ascontiguousarray(b, dtype=np.float32).ravel()
    if not a.size:
        return 0
    return int(np.abs(_ordered(a.view(np.int32)) - _ordered(b.view(np.int32))).max())


def _datasets(g: h5py.Group, prefix="") -> dict:
    out = {}
    for k, v in g.items():
        key = f"{prefix}{k}"
        if isinstance(v, h5py.Dataset):
            out[key] = v
        elif isinstance(v, h5py.Group):
            out.update(_datasets(v, key + "/"))
    return out


def _cmp_array(a: np.ndarray, b: np.ndarray) -> dict:
    r = {"shape_a": list(a.shape), "shape_b": list(b.shape)}
    if a.dtype != b.dtype:
        r["dtype"] = [str(a.dtype), str(b.dtype)]
    if a.shape != b.shape:
        r["status"] = "shape_mismatch"
        return r
    if a.dtype.names or a.dtype.kind in "SUOV":
        rows = np.array([x.tobytes() != y.tobytes() for x, y in zip(a, b)]) if a.ndim else np.array([a.tobytes() != b.tobytes()])
        r["rows_differ"] = int(rows.sum())
        r["status"] = "bitwise" if not rows.any() else "differs"
        if rows.any():
            r["first_rows"] = np.flatnonzero(rows)[:10].tolist()
        return r
    if a.tobytes() == b.tobytes():
        r["status"] = "bitwise"
        r["rows_differ"] = 0
        return r
    af, bf = a.astype(np.float64), b.astype(np.float64)
    if a.dtype.kind == "f" and a.dtype == b.dtype:
        u = {2: np.uint16, 4: np.uint32, 8: np.uint64}[a.dtype.itemsize]
        neq = np.ascontiguousarray(a).view(u) != np.ascontiguousarray(b).view(u)  # bitwise, NaN payload included
    else:
        neq = af != bf
    rows = neq.reshape(neq.shape[0], -1).any(axis=1) if neq.ndim > 1 else neq
    fin = neq & np.isfinite(af) & np.isfinite(bf)
    r.update({"status": "differs" if neq.any() else "bitwise", "elements_differ": int(neq.sum()),
              "rows_differ": int(rows.sum()), "rows": int(rows.size),
              "max_abs": float(np.abs(af[fin] - bf[fin]).max()) if fin.any() else 0.0,
              "first_rows": np.flatnonzero(rows)[:10].tolist()})
    if a.dtype == np.float32 and neq.any():
        r["max_ulp"] = _ulp32(a[neq], b[neq])
    return r


RAGGED = {"Faces Profile": ("Faces Profile Info", "Faces Profile Values"),
          "Faces Area Elevation": ("Faces Area Elevation Info", "Faces Area Elevation Values"),
          "Cells Volume Elevation": ("Cells Volume Elevation Info", "Cells Volume Elevation Values")}


def _cmp_ragged(ga: h5py.Group, gb: h5py.Group, info: str, vals: str) -> dict:
    from accept import curve_diff  # workstream L helper
    ia, ib = ga[info][()], gb[info][()]
    va, vb = ga[vals][()], gb[vals][()]
    va = va.reshape(len(va), -1)
    vb = vb.reshape(len(vb), -1)
    if len(ia) != len(ib):
        return {"status": "shape_mismatch", "rows_a": len(ia), "rows_b": len(ib)}
    if ia.tobytes() == ib.tobytes() and va.tobytes() == vb.tobytes():
        return {"status": "bitwise", "rows": int(len(ia)), "rows_differ": 0}
    diff = count = 0
    max_abs = np.zeros(va.shape[1])
    max_ulp = 0
    curve = np.zeros(max(va.shape[1] - 1, 0))
    first = []
    for k in range(len(ia)):
        a = va[ia[k, 0]:ia[k, 0] + ia[k, 1]]
        b = vb[ib[k, 0]:ib[k, 0] + ib[k, 1]]
        if a.shape == b.shape and a.tobytes() == b.tobytes():
            continue
        diff += 1
        if len(first) < 10:
            first.append(k)
        if a.shape == b.shape:
            max_abs = np.maximum(max_abs, np.abs(a.astype(np.float64) - b.astype(np.float64)).max(axis=0))
            max_ulp = max(max_ulp, _ulp32(a, b))
        else:
            count += 1
        if len(a) and len(b):
            curve = np.maximum(curve, curve_diff(a.astype(np.float64), b.astype(np.float64)))
    return {"status": "differs" if diff else "bitwise", "rows": int(len(ia)), "rows_differ": diff,
            "count_mismatch_rows": count, "max_abs_same_count": [float(x) for x in max_abs],
            "max_ulp_same_count": max_ulp, "max_curve_diff": [float(x) for x in curve], "first_rows": first}


def compare_hdf(a: Path, b: Path) -> dict:
    """Every dataset of every 2D flow area (classification groups included), per dataset; the
    ragged Info/Values tables also per row. Other Geometry datasets: listed when they differ."""
    out: dict = {"a": str(a), "b": str(b), "areas": {}, "other_geometry_differ": [],
                 "attrs_a": root_attrs(a), "attrs_b": root_attrs(b)}
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        A, B = fa["Geometry/2D Flow Areas"], fb["Geometry/2D Flow Areas"]
        for area in sorted(k for k in A if isinstance(A[k], h5py.Group)):
            if area not in B:
                out["areas"][area] = {"status": "missing_in_b"}
                continue
            da, db = _datasets(A[area]), _datasets(B[area])
            r = {}
            for k in sorted(set(da) | set(db)):
                if k not in da or k not in db:
                    r[k] = {"status": "only_in_a" if k in da else "only_in_b"}
                    continue
                r[k] = _cmp_array(da[k][()], db[k][()])
            for fam, (info, vals) in RAGGED.items():
                if info in da and info in db and vals in da and vals in db:
                    r[f"{fam} (per row)"] = _cmp_ragged(A[area], B[area], info, vals)
            out["areas"][area] = r
        oa, ob = _datasets(fa["Geometry"]), _datasets(fb["Geometry"])
        for k in sorted(set(oa) | set(ob)):
            if k.startswith("2D Flow Areas/") and k.split("/")[1] in A:
                continue
            if k not in oa or k not in ob:
                out["other_geometry_differ"].append({"dataset": k, "status": "only_in_a" if k in oa else "only_in_b"})
                continue
            x, y = oa[k][()], ob[k][()]
            if np.asarray(x).tobytes() != np.asarray(y).tobytes() or np.shape(x) != np.shape(y):
                out["other_geometry_differ"].append({"dataset": k, **_cmp_array(np.asarray(x), np.asarray(y))})
    diffs = [f"{ar}/{k}" for ar, r in out["areas"].items() if isinstance(r, dict) and "status" not in r
             for k, v in r.items() if v.get("status") != "bitwise"]
    out["differing_datasets"] = diffs
    out["all_2d_bitwise"] = not diffs and all("status" not in r for r in out["areas"].values())
    return out


def compare(c) -> None:
    runs = sorted(cdir(c).glob(f"native-{NEW}-*.json"))
    runs = [json.loads(r.read_text()) for r in runs if not r.name.endswith(".error.json")]
    runs = [r for r in runs if r.get("ok")]
    rec: dict = {"case": c["id"], "native_702_vs_701": {}, "native_702_repeats": {}}
    for r in runs:
        for ok, op in c["oracles"].items():
            key = f"{r['tag']} vs {ok}"
            log(c, f"compare {key}")
            rec["native_702_vs_701"][key] = compare_hdf(Path(r["output"]), op)
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            key = f"{runs[i]['tag']} vs {runs[j]['tag']}"
            rec["native_702_repeats"][key] = compare_hdf(Path(runs[i]["output"]), Path(runs[j]["output"]))
    # Same-pipeline 7.0.1 control runs (``native <id> c<k> --version 7.0.1``).
    ctl = [json.loads(r.read_text()) for r in sorted(cdir(c).glob(f"native-{OLD}-*.json"))
           if not r.name.endswith(".error.json")]
    ctl = [r for r in ctl if r.get("ok")]
    if ctl:
        rec["native_701ctl_vs_701"] = {}
        rec["native_702_vs_701ctl"] = {}
        rec["native_701ctl_repeats"] = {}
        first = next(iter(c["oracles"]))
        for r in ctl:
            rec["native_701ctl_vs_701"][f"{r['tag']} vs {first}"] = compare_hdf(Path(r["output"]), c["oracles"][first])
            for n in runs:
                rec["native_702_vs_701ctl"][f"{n['tag']} vs {r['tag']}"] = compare_hdf(Path(n["output"]), Path(r["output"]))
        for i in range(len(ctl)):
            for j in range(i + 1, len(ctl)):
                rec["native_701ctl_repeats"][f"{ctl[i]['tag']} vs {ctl[j]['tag']}"] = compare_hdf(
                    Path(ctl[i]["output"]), Path(ctl[j]["output"]))
    if len(c["oracles"]) > 1:
        ks = list(c["oracles"])
        rec["native_701_repeat"] = compare_hdf(c["oracles"][ks[0]], c["oracles"][ks[1]])
    fr = cdir(c) / "fresh.json"
    if fr.exists():
        f = json.loads(fr.read_text())
        d = f.get("delivered", {})
        if d.get("output"):
            rec["fresh_pc702_vs_pc701"] = compare_hdf(Path(d["output"]), c["pristine"])
    write_json(cdir(c) / "compare.json", rec)
    publish(c)


# ----------------------------------------------------------------------------- rust

def rust(c, tag: str) -> None:
    from validation_sweep import compare_bundle, parity_summary  # noqa: E402
    import accept  # noqa: E402

    native_rec = json.loads((cdir(c) / f"native-{NEW}-{tag}.json").read_text())
    g = Path(native_rec["output"])
    d = cdir(c) / f"rust-{tag}"
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    args = ["all", str(g), "--compare", "--report", str(d / "report.json"), "--threads", "8",
            "--sort", "introsort", "--mode", "native", "--out", str(d / "bundle")]
    log(c, f"rust {' '.join(args)}")
    t0 = time.perf_counter()
    r = subprocess.run([str(CLI), *args], capture_output=True, text=True, encoding="utf-8", errors="replace")
    rec: dict = {"case": c["id"], "tag": tag, "binary": str(CLI), "binary_sha256": sha256(CLI), "args": args,
                 "rc": r.returncode, "wall_s": round(time.perf_counter() - t0, 1), "stderr_tail": r.stderr[-4000:]}
    if (d / "report.json").exists():
        rep = json.loads((d / "report.json").read_text(encoding="utf-8"))
        rec["parity_vs_702"] = parity_summary(rep)
        rec["total_seconds"] = rep.get("total_seconds")
    if (d / "bundle" / "manifest.json").exists():
        rec["bundle_vs_702"] = compare_bundle(d / "bundle", g)
        rec["accept_vs_702"] = accept.compare(g, d / "bundle")
        first = next(iter(c["oracles"]))
        rec["bundle_vs_701"] = compare_bundle(d / "bundle", c["oracles"][first])
        rec["bundle_datasets"] = len(rec["bundle_vs_702"])
        rec["bundle_differs_vs_702"] = {k: {kk: v.get(kk) for kk in ("stage", "status", "mismatched_rows", "max_ulp")}
                                        for k, v in rec["bundle_vs_702"].items() if v.get("status") != "bitwise"}
        rec["bundle_differs_vs_701"] = {k: {kk: v.get(kk) for kk in ("stage", "status", "mismatched_rows", "max_ulp")}
                                        for k, v in rec["bundle_vs_701"].items() if v.get("status") != "bitwise"}
        shutil.rmtree(d / "bundle")
    write_json(cdir(c) / f"rust-{tag}.json", rec)
    log(c, f"rust rc={r.returncode} {rec['wall_s']} s; differs vs 7.0.2: "
           f"{list(rec.get('bundle_differs_vs_702', {}))[:8]}")
    publish(c)


# ----------------------------------------------------------------------------- misc

def publish(c) -> None:
    out: dict = {"case": c["id"], "kind": c["kind"]}
    for f in sorted(cdir(c).glob("*.json")):
        out[f.stem] = json.loads(f.read_text())
    write_json(EVIDENCE / f"{c['id']}.json", out)


def clean(c) -> None:
    """Delete only files this workflow created in the staged copy, keeping the JSON records."""
    p = proj(c)
    if p.exists():
        shutil.rmtree(p)
    log(c, "staged copy deleted")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd")
    ap.add_argument("ids", nargs="*")
    ap.add_argument("--version", default=NEW)
    ap.add_argument("--input", default=None, help="native: recompute this HDF instead of the case's pristine input")
    a = ap.parse_args()
    if a.cmd == "list":
        for k, c in CASES.items():
            print(f"{k:22s} {c['kind']:10s} {c['src']}  oracles={list(c['oracles'])}")
        return
    if a.cmd == "_native":
        c = CASES[a.ids[0]]
        rec = native_child(c, a.ids[1], a.version, a.input)
        write_json(cdir(c) / f"native-{a.version}-{a.ids[1]}.json", rec)
        return
    if a.cmd in ("native", "rust"):
        c = CASES[a.ids[0]]
        if a.cmd == "native":
            native(c, a.ids[1], a.version, a.input)
        else:
            rust(c, a.ids[1])
        return
    if a.cmd == "fresh" and a.version != NEW:
        for cid in a.ids:
            fresh(CASES[cid], a.version, ("delivered",))
        return
    fn = {"stage": stage, "fresh": fresh, "compare": compare, "clean": clean, "publish": publish}[a.cmd]
    for cid in a.ids:
        try:
            fn(CASES[cid])
        except Exception as e:  # noqa: BLE001
            log(CASES[cid], f"FAILED {a.cmd}: {e!r}\n{traceback.format_exc()}")


if __name__ == "__main__":
    main()
