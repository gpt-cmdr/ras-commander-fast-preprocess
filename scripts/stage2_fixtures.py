"""Author and replay Bald Eagle 7.0.1 Stage 2 (roughness/classification) fixture variants.

Every edit goes through RAS Commander public APIs:

* ``GeomStorage.set_2d_flow_area_settings`` writes the plain-text keywords
  ``2D Multiple Face Mann n=-1`` / ``2D Composite LC=-1``.
* RAS Mapper reads these flags only from the geometry HDF
  (``Geometry/2D Flow Areas/Attributes`` columns), so the prepared copy is
  passed through ``GeomPreprocessor.run_geometry_preprocessor`` (HEC-RAS
  "Writing Geometry"), which imports the text flags into the HDF.
* ``RasMap.add_infiltration_layer`` / ``RasMap.associate_geometry_layers``
  author Green-Ampt and Deficit & Constant infiltration layers.
* ``RasMap.recompute_property_tables`` (one native worker) replays the 2D
  property tables on disposable copies of the prepared fixture.

Usage (each step is a separate process so pythonnet and h5py never share a
process with conflicting HDF5 runtimes):

    python scripts/stage2_fixtures.py prep <variant>
    python scripts/stage2_fixtures.py run <variant> <repeat>
    python scripts/stage2_fixtures.py report
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import re
import shutil
import sys
import time
from pathlib import Path

from data_roots import LOCAL_ROOT, require_local

ROOT = Path(os.environ.get("RAS_STAGE2_FIXTURE_ROOT") or LOCAL_ROOT / "fixtures")
ARCHIVE_ROOT = Path(r"a local work folder")
# Exact copy of the read-only archived fixture.
SOURCE = Path(os.environ.get("RAS_STAGE2_FIXTURE_SOURCE", r"a local work folder"))
ARCHIVE = Path(
    r"a local work folder"
    r"\fixtures-20261022-followup-native\bald_eagle_701_observed_computed"
)
REPO = Path(__file__).resolve().parents[1]
EVIDENCE = REPO / "evidence" / "stage2-fixtures"
PROJECT = "BaldEagleDamBrk"
GEOM = "g09"
PLAN = "03"
AREA = "BaldEagleCr"
VERSION = "7.0.1"

VARIANTS = {
    "base": {"mfn": False, "clc": False, "infiltration": None},
    "clc": {"mfn": False, "clc": True, "infiltration": None},
    "mfn": {"mfn": True, "clc": False, "infiltration": None},
    "both": {"mfn": True, "clc": True, "infiltration": None},
    "ga": {"mfn": False, "clc": False, "infiltration": "green_ampt"},
    "dc": {"mfn": False, "clc": False, "infiltration": "deficit_constant"},
    "ga-both": {"mfn": True, "clc": True, "infiltration": "green_ampt"},
    # Green-Ampt with the two parameters the 7.0.1 starter layer leaves at -9999 filled in:
    # 7.0.1 treats every Green-Ampt variable as mandatory (spec defect D-2), so plain "ga" fails.
    "ga-full": {"mfn": False, "clc": False, "infiltration": "green_ampt", "fill_ga": True},
    "ga-full-clc": {"mfn": False, "clc": True, "infiltration": "green_ampt", "fill_ga": True},
}
# Values for the Green-Ampt parameters left unset (Brooks-Corey residual water content and pore
# size distribution index of a loam); fixture inputs only, not calibrated.
GA_FILL = {"Residual Soil Water Content": 0.027, "Pore Size Distribution Index": 0.22}
INFIL_FILE = {"green_ampt": "Soils Data/InfilGA.hdf", "deficit_constant": "Soils Data/InfilDC.hdf"}
RUN_COPY = [f"{PROJECT}.prj", f"{PROJECT}.rasmap", f"{PROJECT}.{GEOM}", f"{PROJECT}.{GEOM}.hdf"]
RUN_DIRS = ["Terrain", "Land Classification", "Soils Data"]

PHASES = {
    "stage1_s": re.compile(r"2D Face Profiles Time \(1/4\):\s*([\d.]+)\s*sec"),
    "stage2_s": re.compile(r"2D Manning's n layer time \(2/4\):\s*([\d.]+)\s*sec"),
    "stage3_s": re.compile(r"2D Face Tables time \(3/4\):\s*([\d.]+)\s*sec"),
    "stage4_s": re.compile(r"2D Cell Tables time \(4/4\):\s*([\d.]+)\s*sec"),
    "total_2d_s": re.compile(r"tables complete\s*([\d.]+)\s*sec"),
}


def variant_dir(name: str) -> Path:
    return ROOT / f"be701-{name}"


def report_roots() -> list[Path]:
    """Fixture roots the report searches (``RAS_STAGE2_FIXTURE_ROOTS``, ``;``-separated)."""
    env = os.environ.get("RAS_STAGE2_FIXTURE_ROOTS")
    if env:
        return [Path(p) for p in env.split(";") if p]
    # fixtures-i / fixtures-d: the former a local work folder and a local work folder fixture roots (moved 2026-11-28).
    return [ROOT, ARCHIVE_ROOT, Path(r"a local work folder"), Path(r"a local work folder")]


def find_variant_dir(name: str) -> Path:
    for root in report_roots():
        if (root / f"be701-{name}" / "run1").exists():
            return root / f"be701-{name}"
    return ROOT / f"be701-{name}"


def prep(name: str) -> None:
    dest = require_local((variant_dir(name) / "prep").resolve(), "Stage 2 prep directory")

    from ras_commander import RasMap, init_ras_project
    from ras_commander.geom import GeomStorage
    from ras_commander.geom.GeomPreprocessor import GeomPreprocessor

    spec = VARIANTS[name]
    if dest.exists():
        raise FileExistsError(dest)
    shutil.copytree(
        SOURCE, dest,
        ignore=shutil.ignore_patterns("Precipitation", "source_before_compute", "*.p03*.hdf"),
    )
    geom_text = dest / f"{PROJECT}.{GEOM}"
    GeomStorage.set_2d_flow_area_settings(
        geom_text, AREA,
        spatially_varied_mann_on_faces=spec["mfn"],
        composite_classification=spec["clc"],
        create_backup=False,
    )
    receipt = {"variant": name, "version": VERSION, "source": str(SOURCE.resolve()),
               "producer_directory": str(dest), "spec": spec, "steps": []}
    if spec["infiltration"]:
        out = dest / INFIL_FILE[spec["infiltration"]]
        layer = RasMap.add_infiltration_layer(
            dest / f"{PROJECT}.prj",
            infiltration_method=spec["infiltration"],
            landcover_hdf_path=dest / "Land Classification" / "LandCover.hdf",
            soil_layer_path=dest / "Soils Data" / "Hydrologic Soil Groups.hdf",
            output_hdf_path=out,
            hecras_version=VERSION,
        )
        receipt["steps"].append({"add_infiltration_layer": str(layer)})
        if spec.get("fill_ga"):
            from ras_commander.hdf import HdfInfiltration
            df = HdfInfiltration.get_infiltration_layer_data(out)
            for col, value in GA_FILL.items():
                df.loc[df[col] == -9999.0, col] = value
            HdfInfiltration.set_infiltration_sidecar_parameters(out, df, hecras_version=VERSION)
            receipt["steps"].append({"set_infiltration_sidecar_parameters": GA_FILL})
        assoc = RasMap.associate_geometry_layers(
            dest / f"{PROJECT}.prj", geom_text,
            infiltration_hdf_path=out, hecras_version=VERSION,
        )
        receipt["steps"].append({"associate_geometry_layers": str(assoc)})
    ras = init_ras_project(dest, VERSION)
    t0 = time.perf_counter()
    # The input HDF supplies land-cover and classification associations. The guarded API
    # invalidates stale geometry products while carrying those authored associations forward.
    result = GeomPreprocessor.run_geometry_preprocessor(
        PLAN, ras_object=ras, max_wait=1800, clear_geompre=True,
    )
    receipt["steps"].append({
        "run_geometry_preprocessor": repr(result),
        "success": bool(result),
        "error": getattr(result, "error", None),
        "seconds": round(time.perf_counter() - t0, 2),
    })
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    (EVIDENCE / f"{name}-prep.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))
    if not result:
        raise RuntimeError(f"preprocessor failed: {result!r}")


class Collector(logging.Handler):
    def __init__(self) -> None:
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.lines.extend(record.getMessage().splitlines())


def run(name: str, repeat: int, version: str = VERSION) -> None:
    dest = require_local((variant_dir(name) / f"run{repeat}").resolve(), "Stage 2 replay directory")

    from ras_commander import RasMap

    prep_dir = variant_dir(name) / "prep"
    if dest.exists():
        raise FileExistsError(dest)
    dest.mkdir(parents=True)
    for rel in RUN_COPY:
        shutil.copy2(prep_dir / rel, dest / rel)
    for rel in RUN_DIRS:
        shutil.copytree(prep_dir / rel, dest / rel)
    hdf = dest / f"{PROJECT}.{GEOM}.hdf"
    logger = logging.getLogger("ras_commander._landcover_native")
    collector = Collector()
    logger.addHandler(collector)
    logger.setLevel(logging.INFO)
    t0 = time.perf_counter()
    RasMap.recompute_property_tables(dest / f"{PROJECT}.prj", hdf.with_suffix(""), hecras_version=version)
    wall = time.perf_counter() - t0
    lines = [ln for ln in collector.lines if not ln.startswith("PROGRESS=")]
    phases = {}
    for line in lines:
        for key, pat in PHASES.items():
            m = pat.search(line)
            if m:
                phases[key] = float(m.group(1))
    receipt = {"variant": name, "repeat": repeat, "version": version,
               "producer_directory": str(dest), "prep_directory": str(prep_dir.resolve()),
               "wall_s": round(wall, 3), "phases": phases,
               "native_lines": lines}
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    (EVIDENCE / f"{name}-{version}-run{repeat}.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: receipt[k] for k in ("variant", "repeat", "wall_s", "phases")}))


# ---------------------------------------------------------------- inventory / report

NOTES = {
    "ga": "Green-Ampt with the starter layer (Residual Soil Water Content and Pore Size Distribution "
          "Index stored as -9999): HEC-RAS 7.0.1 property-table computation fails, consistent with "
          "defect D-2 (all Green-Ampt variables mandatory). The prep geometry HDF kept the previous "
          "SCS tables; no run copies exist. See ga-full for the filled layer.",
    "both": "The archived H: prep has 21 calibration rows. RAS Mapper on H: dropped LCMann "
            "overrides in the MFN polyline pass (D-5). Local Mapper applies the overrides with "
            "either the archived 21-row input or the fresh 17-row input.",
    "network_share": "Infiltration variants are prepared off the H: share; on it RAS Mapper "
                     "doubles the UNC prefix of the layer's relative land cover dependency and the "
                     "prep blocks on a 'Could not find required data file' dialog.",
}

def _json(value):
    import numpy as np
    if isinstance(value, bytes):
        return value.decode("ascii", errors="backslashreplace")
    if isinstance(value, np.ndarray):
        return _json(value.tolist())
    if isinstance(value, list):
        return [_json(v) for v in value]
    if isinstance(value, np.generic):
        return _json(value.item())
    if isinstance(value, float) and value != value:
        return "NaN"
    return value


def inventory(path: Path) -> dict:
    """Hash every dataset (decoded storage bytes) and every attribute in an HDF file."""
    import h5py

    out: dict = {}
    with h5py.File(path, "r") as f:
        out["/"] = {"attrs": {k: _json(f.attrs[k]) for k in f.attrs}}

        def visit(name, obj):
            rec = {"attrs": {k: _json(obj.attrs[k]) for k in obj.attrs}}
            if isinstance(obj, h5py.Dataset):
                rec["shape"] = list(obj.shape) if obj.shape is not None else None
                rec["dtype"] = str(obj.dtype)
                if obj.dtype.hasobject or obj.shape is None:
                    rec["sha256"] = None
                else:
                    rec["sha256"] = hashlib.sha256(obj[()].tobytes()).hexdigest()
            out[name] = rec
        f.visititems(visit)
    return out


VOLATILE = re.compile(r"(Date|Time|Last Computed|Last Modified)", re.I)


def diff(a: dict, b: dict, ignore_volatile: bool = True) -> dict:
    added = sorted(set(b) - set(a))
    removed = sorted(set(a) - set(b))
    changed, attr_changed = [], []
    for key in sorted(set(a) & set(b)):
        ra, rb = a[key], b[key]
        if {k: ra.get(k) for k in ("shape", "dtype", "sha256")} != {k: rb.get(k) for k in ("shape", "dtype", "sha256")}:
            changed.append(key)
        for attr in sorted(set(ra["attrs"]) | set(rb["attrs"])):
            if ignore_volatile and VOLATILE.search(attr):
                continue
            if ra["attrs"].get(attr) != rb["attrs"].get(attr):
                attr_changed.append(f"{key}@{attr}")
    return {"added": added, "removed": removed, "changed": changed, "attr_changed": attr_changed}


def report() -> None:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from oracle import capture

    import h5py
    import numpy as np

    summary: dict = {"hecras_version": VERSION, "fixture_roots": [str(r) for r in report_roots()],
                     "variants": {}, "notes": NOTES}
    inv: dict = {}
    for name in VARIANTS:
        vdir = find_variant_dir(name)
        if not (vdir / "run1").exists():
            continue
        runs = sorted(p for p in vdir.glob("run*") if (p / f"{PROJECT}.{GEOM}.hdf").exists())
        invs = {p.name: inventory(p / f"{PROJECT}.{GEOM}.hdf") for p in runs}
        prep_inv = inventory(vdir / "prep" / f"{PROJECT}.{GEOM}.hdf")
        inv[name] = invs["run1"]
        receipts = {}
        for p in runs:
            r = EVIDENCE / f"{name}-{p.name}.json"
            if r.exists():
                d = json.loads(r.read_text(encoding="utf-8"))
                receipts[p.name] = {"wall_s": d["wall_s"], "phases": d["phases"],
                                    "stage2_lines": [ln for ln in d["native_lines"] if "(2/4)" in ln or "Computing 2D" in ln]}
        rep = {p: diff(invs["run1"], invs[p]) for p in invs if p != "run1"}
        repeatable = all(not d["added"] and not d["removed"] and not d["changed"] and not d["attr_changed"]
                         for d in rep.values()) and len(rep) >= 1
        summary["variants"][name] = {
            "spec": VARIANTS[name],
            "paths": {"prep": str(vdir / "prep"), **{p.name: str(p) for p in runs}},
            "repeats": len(invs),
            "repeats_byte_identical": repeatable,
            "repeatability_vs_run1": rep,
            "run1_vs_prep": diff(prep_inv, invs["run1"]),
            "runs": receipts,
        }
        # oracle manifest (frozen external fixture)
        deps = [Path(f"{PROJECT}.prj"), Path(f"{PROJECT}.rasmap"),
                Path("Land Classification/LandCover.hdf"), Path("Land Classification/LandCover.tif"),
                Path("Terrain/Terrain50.hdf"), Path("Terrain/Terrain50.baldeagledem.tif"),
                Path("Terrain/Terrain50.dtm_20ft.tif"), Path("Soils Data/Infiltration.hdf")]
        if VARIANTS[name]["infiltration"]:
            deps += [Path(INFIL_FILE[VARIANTS[name]["infiltration"]]),
                     Path("Soils Data/Hydrologic Soil Groups.hdf"), Path("Soils Data/Hydrologic Soil Groups.tif")]
        oracle_path = REPO / "oracles" / f"bald-eagle-701-{name}-mapper.json"
        if not oracle_path.exists():
            record = capture(vdir / "run1" / f"{PROJECT}.{GEOM}.hdf", deps)
            oracle_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        # Stage 2 dump: classification families + Manning products + anything differing from base
        hdf = vdir / "run1" / f"{PROJECT}.{GEOM}.hdf"
        prefix = f"Geometry/2D Flow Areas/{AREA}"
        with h5py.File(hdf, "r") as f:
            g = f[prefix]
            arrays = {}
            keys = [k for k in g if isinstance(g[k], h5py.Dataset) and ("Mann" in k or "Area Elevation" in k)]
            for k in keys:
                arrays[k] = g[k][()]
            for fam in ("Infiltration", "Percent Impervious", "Sediment Bed Material", "Porosity"):
                if fam in g:
                    def grab(sub, obj, fam=fam):
                        if isinstance(obj, h5py.Dataset):
                            arrays[f"{fam}/{sub}"] = obj[()]
                    g[fam].visititems(grab)
            lc = f.get("Geometry/Land Cover (Manning's n)")
            if lc is not None:
                for k in lc:
                    if isinstance(lc[k], h5py.Dataset):
                        arrays[f"LandCover/{k}"] = lc[k][()]
            area_attrs = {k: _json(g.attrs[k]) for k in g.attrs}
        np.savez_compressed(vdir / "stage2_outputs.npz", **{k.replace("/", "__"): v for k, v in arrays.items()})
        summary["variants"][name]["area_attrs"] = area_attrs
        summary["variants"][name]["stage2_dump"] = str(vdir / "stage2_outputs.npz")
    if "base" in inv:
        summary["diff_vs_base"] = {n: diff(inv["base"], i) for n, i in inv.items() if n != "base"}
        archive = inventory(ARCHIVE / f"{PROJECT}.{GEOM}.hdf")
        summary["base_vs_archive"] = diff(archive, inv["base"])
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    (EVIDENCE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {EVIDENCE / 'summary.json'}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prep"); p.add_argument("variant", choices=VARIANTS)
    r = sub.add_parser("run"); r.add_argument("variant", choices=VARIANTS); r.add_argument("repeat", type=int)
    r.add_argument("--version", choices=("7.0.1", "7.0.2"), default=VERSION)
    sub.add_parser("report")
    args = parser.parse_args()
    if args.cmd == "prep":
        prep(args.variant)
    elif args.cmd == "run":
        run(args.variant, args.repeat, args.version)
    else:
        report()


if __name__ == "__main__":
    main()
