"""Native HEC-RAS 7.0.2 geometry preprocessing references for workstream S2.

Every run goes through ras-commander (a local work folder) on a fresh
copy under this folder, one job at a time. Usage:
    python run_native.py stage
    python run_native.py run CASE:PLAN [CASE:PLAN ...]
"""
import hashlib, json, os, shutil, sys
from pathlib import Path
sys.path.insert(0, r"a local work folder")
ROOT = Path(__file__).resolve().parent
os.environ["TEMP"] = str(ROOT / "temp"); os.environ["TMP"] = os.environ["TEMP"]
Path(os.environ["TEMP"]).mkdir(exist_ok=True)
from ras_commander import RasExamples, RasPrj, RasPlan, RasCurrency, init_ras_project
from ras_commander.geom import GeomPreprocessor
import h5py

CASES = {
    "inline": "Inline Structure with Gated Spillways",
    "latweir": "Lateral Structure Overflow Weir",
    "latreach": "Lateral Structure connected to a River Reach",
    "latgates": "Lateral Strcuture with Gates",
    "latculv": "Lateral Structure with Culverts and Gates",
    "latweirculv": "Lateral Structure with Culverts",
    "saconn": "Storage Area Hydraulic Connection",
    "dam": "Dam Breaching",
    "diamond": "Example 17 - Unsteady Flow Application",
    "overflow": "Example 21 - Overflow Gates",
    "rulepool": "Rule Operations",
    "junction": "JunctionHydraulics",
    "threereach": "Multiple Reaches with Hydraulic Structures",
    "leveebreach": "Levee Breaching",
    "splitlw": "Example 15 - Split Flow Junction with Lateral Weir",
    "hager": "Example 20 - HagerLatWeir",
    "saleak": "Example 22 - Groundwater Interflow",
    "bald": "BaldEagleCrkMulti2D",
    "orleans": "Example 23 - Urban Modeling",
    "mannings": "Example 24 - Mannings-n-Calibration",
}

def stage(cases):
    for case in cases:
        dest = ROOT / "stock" / case
        if not dest.exists():
            print("extract", case, flush=True)
            RasExamples.extract_project(CASES[case], output_path=dest)
        for plan in sorted(dest.rglob("*.p[0-9][0-9]")):
            lines = plan.read_text(encoding="cp1252", errors="replace").splitlines()
            print(case, plan.relative_to(ROOT), "|", ", ".join(x for x in lines if x.startswith(("Plan Title=", "Geom File=", "Flow File="))), flush=True)

def digest(path):
    out = {}
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                a = obj[()]
                b = a.tobytes() if hasattr(a, "tobytes") else bytes(a)
                out[name] = {"shape": list(obj.shape), "dtype": obj.dtype.str if obj.dtype.names is None else str(obj.dtype.descr), "sha256": hashlib.sha256(b).hexdigest()}
        f.visititems(visit)
    return out

def run(case, plan, max_wait, stem=None):
    stock = next(p.parent for p in sorted((ROOT / "stock" / case).rglob("*.prj"))
                 if p.with_suffix(".p" + plan).exists() and (stem is None or p.stem == stem))
    receipts = {}
    for label in ("a", "b"):
        dest = ROOT / "runs" / f"{case}{'-' + stem if stem else ''}-p{plan}{os.environ.get('RUN_TAG', '')}-{label}"
        if dest.exists():
            raise RuntimeError(f"run folder exists: {dest}")
        shutil.copytree(stock, dest, ignore=shutil.ignore_patterns("*.p[0-9][0-9].hdf", "*.tmp.hdf", "*.bak"))
        prj = RasPrj()
        init_ras_project(dest, "7.0.2", ras_object=prj, hide_intro=True)
        # Ras.exe 7.0.2 computes every plan of a multi-plan project during a
        # single geometry-only launch; keep only the selected plan in the copy.
        others = [p for p in prj.plan_df["plan_number"].tolist() if str(p) != plan]
        for other in others:
            RasPlan.delete_plan(other, permanent_delete=True, ras_object=prj)
        if others:
            prj = RasPrj()
            init_ras_project(dest, "7.0.2", ras_object=prj, hide_intro=True)
        assert prj.plan_df["plan_number"].tolist() == [plan], prj.plan_df["plan_number"].tolist()
        # Deleting the current plan removes the project's Current Plan line; a project
        # without one makes Ras.exe wait on a dialog.
        prj.set_current_plan(plan)
        geom = RasCurrency.get_geom_hdf_path(plan, ras_object=prj)
        result = GeomPreprocessor.run_geometry_preprocessor(
            plan, ras_object=prj, force=True, geometry_only=True, clear_geompre=True,
            max_wait=max_wait, native_worker_threads=1)
        receipt = {"case": case, "plan": plan, "success": result.success, "error": result.error,
                   "geometry": str(geom)}
        if geom.exists():
            receipt["geometry_datasets"] = digest(geom)
        (dest / "_receipt.json").write_text(json.dumps(receipt, indent=1, default=str), encoding="utf-8")
        receipts[label] = receipt
        print(case, plan, label, result.success, result.error, flush=True)
    a, b = (receipts[k].get("geometry_datasets", {}) for k in "ab")
    diff = sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k))
    print(case, plan, "repeat-diff", len(a), len(b), diff, flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "stage":
        stage(sys.argv[2:] or list(CASES))
    else:
        wait = int(os.environ.get("MAX_WAIT", "900"))
        for pair in sys.argv[2:]:
            parts = pair.split(":")
            case, plan = parts[0], parts[-1]
            run(case, plan, wait, parts[1] if len(parts) == 3 else None)
