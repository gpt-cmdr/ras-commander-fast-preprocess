"""Workstream P item 6: how native 7.0.1 resolves a geometry layer association that does not exist.
python chipvar.py make <variant> | oracle <variant>. Every native action: RasMap.recompute_property_tables."""
import json, re, shutil, sys, hashlib, time
from pathlib import Path
import sys as _sys; from pathlib import Path as _P; _sys.path.insert(0, str(_P(__file__).resolve().parents[1]))
from data_roots import ORACLE_ROOT, require_local  # FAST_PREPROCESS_ORACLE_ROOT
SRC = ORACLE_ROOT / "chippewa-g01"  # read only
ROOT = require_local(Path(r"a local work folder"), "variant root")
SKIP = {"Chippewa_2D.g01.oracle.hdf", "Chippewa_2D.g01.oracle-lcref.hdf", "Chippewa_2D.g01.pc.hdf", "Chippewa_2D.p02.hdf"}
def make(v):
    d = ROOT / v
    if d.exists(): raise SystemExit(f"{d} exists")
    shutil.copytree(SRC / "src", d, ignore=lambda p, names: [n for n in names if n in SKIP or n.endswith(".bak")])
    shutil.copy2(SRC / "pristine" / "Chippewa_2D.g01.hdf", d / "Chippewa_2D.g01.hdf")
    rm = d / "Chippewa_2D.rasmap"; t = rm.read_text(encoding="utf-8")
    ed = d / "External Dependencies"
    if v == "rename_file":   # file and rasmap path renamed, layer name kept
        for ext in ("hdf", "tif"): (ed / f"Mannings_n.{ext}").rename(ed / f"Roughness_LC.{ext}")
        t = t.replace(r'Filename=".\External Dependencies\Mannings_n.hdf"', r'Filename=".\External Dependencies\Roughness_LC.hdf"')
    elif v == "rename_layer":  # layer name changed, file kept
        t = t.replace('Name="Mannings_n" Type="LandCoverLayer"', 'Name="Roughness" Type="LandCoverLayer"')
    elif v == "rename_both":
        for ext in ("hdf", "tif"): (ed / f"Mannings_n.{ext}").rename(ed / f"Roughness_LC.{ext}")
        t = t.replace(r'Filename=".\External Dependencies\Mannings_n.hdf"', r'Filename=".\External Dependencies\Roughness_LC.hdf"')
        t = t.replace('Name="Mannings_n" Type="LandCoverLayer"', 'Name="Roughness" Type="LandCoverLayer"')
    elif v == "no_layer":     # land cover layer removed from the rasmap
        t = re.sub(r'\s*<Layer Name="Mannings_n" Type="LandCoverLayer".*?</Layer>(?=\s*<Layer Name="Sediment)', '\n', t, flags=re.S)
    elif v == "subfolder":    # file moved to a subfolder of the project, rasmap path updated
        (d / "LC").mkdir()
        for ext in ("hdf", "tif"): (ed / f"Mannings_n.{ext}").rename(d / "LC" / f"Mannings_n.{ext}")
        t = t.replace(r'Filename=".\External Dependencies\Mannings_n.hdf"', r'Filename=".\LC\Mannings_n.hdf"')
    elif v == "beside_stale":  # no rasmap layer, but the file exists where the stale path's name would sit in the project dir
        t = re.sub(r'\s*<Layer Name="Mannings_n" Type="LandCoverLayer".*?</Layer>(?=\s*<Layer Name="Sediment)', '\n', t, flags=re.S)
        for ext in ("hdf", "tif"): shutil.copy2(ed / f"Mannings_n.{ext}", d / f"Mannings_n.{ext}")
    elif v in ("root_only", "lcdest_only", "geomdir_parent"):
        dest = {"root_only": d, "lcdest_only": d / "Land Classification", "geomdir_parent": d.parent / "Chippewa"}[v]
        dest.mkdir(exist_ok=True)
        for ext in ("hdf", "tif"): (ed / f"Mannings_n.{ext}").rename(dest / f"Mannings_n.{ext}")
        t = re.sub(r'\s*<Layer Name="Mannings_n" Type="LandCoverLayer".*?</Layer>(?=\s*<Layer Name="Sediment)', chr(10), t, flags=re.S)
    elif v == "both_literal_and_ed":
        dest = d.parent / "Chippewa"; dest.mkdir(exist_ok=True)
        for ext in ("hdf", "tif"): shutil.copy2(ed / f"Mannings_n.{ext}", dest / f"Mannings_n.{ext}")
    elif v != "base": raise SystemExit("unknown variant")
    assert v not in ("no_layer", "beside_stale") or 'Name="Mannings_n" Type="LandCoverLayer"' not in t, "layer not removed"
    rm.write_text(t, encoding="utf-8")
    # Mark every land cover file the variant can reach with n + 0.01 (+0.02 beside the stale path),
    # so the output shows which file native read; then touch the terrain so native recomputes.
    import h5py, numpy as np, os
    marks = [(p, 0.01) for p in list(d.glob("External Dependencies/*.hdf")) + list(d.glob("LC/*.hdf")) + list(d.glob("Land Classification/*.hdf"))]
    marks += [(d / "Mannings_n.hdf", 0.02 if v == "beside_stale" else 0.03), (d.parent / "Chippewa" / "Mannings_n.hdf", 0.04)]
    for q, dn in marks:
        if not q.exists() or "100ft" in q.name or "Sediment" in q.name: continue
        with h5py.File(q, "a") as f:
            v_ = f["Variables"][()]; v_["ManningsN"] += np.float32(dn); f["Variables"][...] = v_
    os.utime(ed / "100ft.hdf")
def oracle(v):
    from ras_commander import RasMap
    d = ROOT / v; t0 = time.perf_counter(); err = None
    h0 = hashlib.sha256((d / "Chippewa_2D.g01.hdf").read_bytes()).hexdigest()
    try:
        RasMap.recompute_property_tables(d / "Chippewa_2D.prj", d / "Chippewa_2D.g01", hecras_version="7.0.1")
    except Exception as e: err = f"{type(e).__name__}: {e}"[:600]
    import h5py, numpy as np
    rec = {"variant": v, "wall_s": round(time.perf_counter() - t0, 2), "error": err,
           "recomputed": hashlib.sha256((d / "Chippewa_2D.g01.hdf").read_bytes()).hexdigest() != h0}
    o = h5py.File(SRC / "src" / "Chippewa_2D.g01.oracle.hdf", "r")["Geometry/2D Flow Areas/Perimeter 1"]
    with h5py.File(d / "Chippewa_2D.g01.hdf", "r") as f:
        g = f["Geometry/2D Flow Areas/Perimeter 1"]
        for k in ["Cells Center Manning's n", "Faces Area Elevation Values", "Sediment Bed Material/Cell Center Classifications"]:
            if k not in g: rec[k] = "absent"; continue
            a_, b_ = g[k][()], o[k][()]
            if a_.shape != b_.shape: rec[k] = f"shape {a_.shape} vs oracle {b_.shape}"; continue
            rec[k] = "same as oracle" if a_.tobytes() == b_.tobytes() else f"differs on {int((a_ != b_).sum())}; median delta {float(np.median((a_ - b_)[a_ != b_])) if a_.dtype.kind == 'f' else '-'}"
    (d / "result.json").write_text(json.dumps(rec, indent=1)); print(json.dumps(rec))
if __name__ == "__main__":
    {"make": make, "oracle": oracle}[sys.argv[1]](sys.argv[2])
