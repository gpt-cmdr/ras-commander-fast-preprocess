"""Run a clean HEC-RAS 7.0.2 steady plan through RAS Commander on I:.

Steady output stores the converged stage at every cross section, including
the approach sections of each bridge, so a bridge's low-flow method can be
checked from an exact native downstream stage. Optional method overrides are
applied to named bridges with GeomBridge.set_hydraulic_methods.
"""

import argparse
import hashlib
import json
import shutil
import time
from pathlib import Path

from ras_commander import RasCmdr, RasPlan, RasPrj, init_ras_project
from ras_commander.geom import GeomBridge

from bridge_native_runtime import MIN_NATIVE_WAIT_SECONDS, native_wait, require_clb06_lease


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="extracted example project")
    parser.add_argument("plan")
    parser.add_argument("output", type=Path, help="new directory on I:")
    parser.add_argument("--bridge", action="append", default=[],
                        help="River|Reach|RS of a bridge to override")
    parser.add_argument("--method", choices=["energy", "momentum", "yarnell"])
    parser.add_argument("--momentum-cd", type=float, default=1.2)
    parser.add_argument("--yarnell-k", type=float, default=1.05)
    parser.add_argument("--max-wait", type=native_wait, default=MIN_NATIVE_WAIT_SECONDS)
    parser.add_argument("--native-queue-ticket", help="lease ticket from the CLB06 launcher with a live heartbeat")
    args = parser.parse_args()
    out = args.output.resolve()
    if out.drive.upper() != "I:":
        parser.error("native runs must use a local directory on I:")
    require_clb06_lease(args.native_queue_ticket)
    out.mkdir(parents=True)
    for path in args.source.iterdir():
        name = path.name.lower()
        if path.is_file() and not name.endswith(".hdf") and ".c0" not in name and "comp" not in name:
            shutil.copyfile(path, out / path.name)
    project = RasPrj()
    init_ras_project(out, "7.0.2", ras_object=project, hide_intro=True)
    plan_path = Path(RasPlan.get_plan_path(args.plan, ras_object=project))
    geom_number = project.plan_df.loc[
        project.plan_df["full_path"].map(Path) == plan_path, "geometry_number"].iloc[0]
    geom_path = Path(RasPlan.get_geom_path(geom_number, ras_object=project))
    changes = []
    for bridge in args.bridge:
        river, reach, rs = bridge.split("|")
        method = args.method
        changes.append(GeomBridge.set_hydraulic_methods(
            geom_path, river, reach, rs, low_flow_method=method, high_flow_method="energy",
            use_energy=method == "energy", use_momentum=method == "momentum",
            use_yarnell=method == "yarnell", use_wspro=False,
            momentum_cd=args.momentum_cd if method == "momentum" else None,
            yarnell_k=args.yarnell_k if method == "yarnell" else None,
            create_backup=False))
    RasPlan.set_geom_preprocessor(plan_path, run_htab=-1, use_ib_tables=0, ras_object=project)
    require_clb06_lease(args.native_queue_ticket)
    start = time.perf_counter()
    result = RasCmdr.compute_plan(args.plan, ras_object=project, force_rerun=True, max_runtime=args.max_wait)
    seconds = time.perf_counter() - start
    hdf = plan_path.with_suffix(plan_path.suffix + ".hdf")
    if not hdf.is_file():
        raise SystemExit(f"no plan HDF: {result}")
    receipt = {
        "source": str(args.source), "plan": args.plan, "method": args.method,
        "bridges": args.bridge, "native_wall_seconds": seconds, "result": str(result),
        "changes": [{k: str(v) for k, v in c.items()} for c in changes],
        "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in sorted(out.iterdir()) if p.suffix.lower() in {".hdf"} or p.name == geom_path.name},
    }
    (out / "steady.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: receipt[k] for k in ("native_wall_seconds", "result")}))


if __name__ == "__main__":
    main()
