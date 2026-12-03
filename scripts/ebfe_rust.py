"""Rust parity and benchmarks against native 7.0.1 oracles for workstream G (eBFE/BLE models).

Uses the existing workspace tools only (no crate is modified):

* Stage 1: ``ras-preprocess stage1 <oracle> --compare --chain-stage3 --sort <s>``.
* Stage 3 on stored native profiles: ``scripts/dump_stage3_fixture.py`` then the
  ``stage3_emit`` example (bitwise faces, max ulp, long faces, 1/2/4/8-thread equality) and
  ``stage3_bench`` (timing).
* Stage 2: the ``stage2_parity`` test, pointed at the oracle through
  ``RAS_PREPROCESS_STAGE2_WEISE`` / ``RAS_PREPROCESS_STAGE2_VARIANTS=weise-701``
  (native-compatible bitwise plus the corrected departure), and the ``stage2_bench`` example.
* Stage 4: ``ras-preprocess stage4 <oracle> --compare``.
* Thread invariance: Stage 1 and Stage 4 result files written at 1 and 8 threads are compared
  dataset by dataset.

Subcommands::

    python scripts/ebfe_rust.py parity <oracle g.hdf> <out_dir> [--sort legacy] [--skip ...]
    python scripts/ebfe_rust.py bench  <oracle g.hdf> <out_dir> [--threads 1,2,4,8] [--repeats 3]
                                       [--stages 1,2,3,4,all] [--bin-dir DIR] [--label L]

``bench`` times production-style runs (``--out`` to a scratch file on the output volume,
deleted afterwards, rather than ``--compare``), so a stage reads only what it needs.
``--bin-dir`` selects the binaries (``ras-preprocess.exe`` and the examples, in ``DIR`` or
``DIR/examples``; default ``$CARGO_TARGET_DIR/release``), e.g. a saved baseline build. Stage
``all`` is ``ras-preprocess all`` (Stages 1-4 in one process; workstream H). Every record names
the binary label and the volume the inputs were read from.

Every timed invocation is a separate process, run serially, with host load sampled
(``scripts/ebfe_load.py``). A contended measurement is repeated up to ``--retries`` times.
Results: ``<out_dir>/parity.json`` and ``<out_dir>/bench.jsonl``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import psutil

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ebfe_load import LoadMonitor, contended, wait_for_quiet  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", r"a local work folder"))
CLI = TARGET / "release" / "ras-preprocess.exe"
EX = TARGET / "release" / "examples"


def use_bin_dir(d: Path) -> None:
    """Point CLI/EX at a build directory (examples in DIR/examples or DIR itself)."""
    global CLI, EX
    CLI = d / "ras-preprocess.exe"
    EX = d / "examples" if (d / "examples").is_dir() else d


def volume_of(p: Path) -> str:
    """Drive letter and kind (local/network) a path is read from."""
    drive = p.resolve().drive
    if os.name != "nt":
        return drive
    import ctypes
    kind = {2: "removable", 3: "local", 4: "network"}.get(ctypes.windll.kernel32.GetDriveTypeW(drive + "\\"), "other")
    return f"{drive} {kind}"
LONG = 1000


def wait_quiet(threshold_pct: float = 60.0, window_s: float = 5.0, max_wait_s: float = 60.0) -> dict:
    """Wait until whole-host CPU stays below `threshold_pct` for `window_s` (bounded)."""
    t0 = time.perf_counter()
    while True:
        busy = psutil.cpu_percent(interval=window_s)
        waited = time.perf_counter() - t0
        if busy < threshold_pct or waited >= max_wait_s:
            return {"waited_s": round(waited, 1), "busy_pct_at_start": busy, "quiet": busy < threshold_pct}


# Pre-run quiet gate (workstream I). None keeps the old short gate (`wait_quiet`); a dict holds
# `wait_for_quiet` arguments: other load below `max_other_cpus` for `hold_s`, waited for up to
# `max_wait_s`. A run whose gate timed out is still run, and recorded as contended.
GATE: dict | None = None


def sh(cmd: list, env: dict | None = None, monitor: bool = False, cwd: Path | None = None) -> dict:
    gate = None
    if monitor:
        gate = wait_quiet() if GATE is None else wait_for_quiet(
            log=lambda m: print(time.strftime("%H:%M:%S"), m, flush=True), **GATE)
    e = dict(os.environ)
    e.update(env or {})
    t0 = time.perf_counter()
    proc = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            env=e, cwd=str(cwd) if cwd else None, text=True, encoding="utf-8",
                            errors="replace")
    mon = None
    if monitor:
        mon = LoadMonitor(own=psutil.Process(proc.pid), include_self=True)
        mon.__enter__()
    out, err = proc.communicate()
    wall = time.perf_counter() - t0
    if mon:
        mon.__exit__(None, None, None)
        child = child_cpu_seconds(proc)
        if child is not None:  # exact, even for a child that exited between samples
            mon.own_cpu = child
    rec = {"cmd": [str(c) for c in cmd], "rc": proc.returncode, "wall_s": round(wall, 3),
           "stdout": out, "stderr": err[-4000:]}
    peak = child_peak_working_set(proc)
    if peak is not None:
        rec["peak_working_set_mib"] = round(peak / 2**20, 1)
    if mon:
        rec["load"] = mon.summary()
        rec["load"]["quiet_gate"] = gate
        if GATE is None:
            rec["contended"] = contended(rec["load"])
        else:  # gated runs: contended only on mean other load above the gate threshold, or a timed-out gate
            rec["contended"] = ((rec["load"]["other_load_cpus"] or 0) > GATE["max_other_cpus"]
                                or not gate["quiet"])
    return rec


def child_peak_working_set(proc: subprocess.Popen) -> int | None:
    """Peak working set (bytes) of an exited child, from its still-open Windows process handle
    (``GetProcessMemoryInfo``; exact, unlike sampling)."""
    if os.name != "nt":
        return None
    import ctypes
    from ctypes import wintypes

    class PMC(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]

    pmc = PMC()
    pmc.cb = ctypes.sizeof(PMC)
    fn = ctypes.windll.psapi.GetProcessMemoryInfo
    fn.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
    if not fn(wintypes.HANDLE(int(proc._handle)), ctypes.byref(pmc), pmc.cb):
        return None
    return int(pmc.PeakWorkingSetSize)


def child_cpu_seconds(proc: subprocess.Popen) -> float | None:
    """User + kernel CPU of an exited child, from its still-open Windows process handle."""
    if os.name != "nt":
        return None
    import ctypes
    from ctypes import wintypes
    ft = [wintypes.FILETIME() for _ in range(4)]
    ok = ctypes.windll.kernel32.GetProcessTimes(wintypes.HANDLE(int(proc._handle)), *[ctypes.byref(f) for f in ft])
    if not ok:
        return None
    val = lambda f: ((f.dwHighDateTime << 32) | f.dwLowDateTime) / 1e7
    return val(ft[2]) + val(ft[3])


def hash_datasets(path: Path) -> dict:
    out = {}
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                out[name] = hashlib.sha256(np.ascontiguousarray(obj[()]).tobytes()).hexdigest()
        f.visititems(visit)
    return out


def long_faces(oracle: Path) -> dict:
    with h5py.File(oracle, "r") as f:
        res = {}
        for name, g in f["Geometry/2D Flow Areas"].items():
            if isinstance(g, h5py.Group) and "Faces Profile Info" in g:
                c = g["Faces Profile Info"][:, 1]
                res[name] = {"faces": int(c.size), "long_faces": int((c > LONG).sum()),
                             "max_points": int(c.max()), "long_face_ids": np.nonzero(c > LONG)[0][:200].tolist()}
        return res


def strip(d):
    """Drop bulky lists from tool reports."""
    if isinstance(d, dict):
        return {k: strip(v) for k, v in d.items()
                if not (isinstance(v, list) and len(v) > 50)}
    return d


def parity(oracle: Path, out: Path, sort: str, skip: set[str], units: str | None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rep: dict = {"oracle": str(oracle), "sort": sort, "long_faces": long_faces(oracle)}
    pfile = out / "parity.json"
    if pfile.exists():
        rep.update(json.loads(pfile.read_text(encoding="utf-8")))

    def save():
        pfile.write_text(json.dumps(rep, indent=2, default=str) + "\n", encoding="utf-8")

    if "1" not in skip:
        for s in [sort] + (["introsort" if sort == "legacy" else "legacy"] if "1x" not in skip else []):
            r = sh([CLI, "stage1", oracle, "--compare", "--chain-stage3", "--sort", s, "--report",
                    out / f"stage1-{s}.json"])
            rep[f"stage1_{s}"] = {"rc": r["rc"], "wall_s": r["wall_s"], "stderr": r["stderr"][-1500:]}
            if r["rc"] == 0:
                rep[f"stage1_{s}"]["report"] = strip(json.loads((out / f"stage1-{s}.json").read_text()))
            save()
    if "3" not in skip:
        dump = out / "stage3-dump"
        r = sh([sys.executable, REPO / "scripts" / "dump_stage3_fixture.py", oracle, dump,
                "--producer", "compute-property-tables"])
        rep["stage3_dump"] = {"rc": r["rc"], "stderr": r["stderr"][-1500:]}
        if r["rc"] == 0:
            r = sh([EX / "stage3_emit.exe", dump, out / "stage3-rust"])
            rep["stage3"] = {"rc": r["rc"], "wall_s": r["wall_s"], "stderr": r["stderr"][-1500:]}
            try:
                rep["stage3"]["report"] = strip(json.loads(r["stdout"]))
            except json.JSONDecodeError:
                rep["stage3"]["stdout"] = r["stdout"][-6000:]
        save()
    if "2" not in skip:
        env = {"RAS_PREPROCESS_STAGE2_WEISE": str(oracle), "RAS_PREPROCESS_STAGE2_VARIANTS": "weise-701",
               "RAS_PREPROCESS_STAGE2_REPORT": str(out / "stage2"), "CARGO_TARGET_DIR": str(TARGET)}
        r = sh(["cargo", "test", "--release", "-p", "ras-preprocess-terrain", "--test", "stage2_parity",
                "--", "--nocapture"], env=env, cwd=REPO)
        rep["stage2"] = {"rc": r["rc"], "wall_s": r["wall_s"], "log": r["stderr"][-4000:]}
        rf = out / "stage2" / "weise-701.json"
        if rf.exists():
            rep["stage2"]["report"] = json.loads(rf.read_text(encoding="utf-8"))
        save()
    if "4" not in skip:
        r = sh([CLI, "stage4", oracle, "--compare", "--report", out / "stage4.json"])
        rep["stage4"] = {"rc": r["rc"], "wall_s": r["wall_s"], "stderr": r["stderr"][-1500:]}
        if r["rc"] == 0:
            rep["stage4"]["report"] = strip(json.loads((out / "stage4.json").read_text()))
        save()
    if "inv" not in skip:
        inv: dict = {}
        for stage, extra in (("stage1", ["--sort", sort]), ("stage4", [])):
            hashes = {}
            for n in (1, 8):
                f = out / f"inv-{stage}-t{n}.hdf"
                if f.exists():
                    f.unlink()
                r = sh([CLI, stage, oracle, "--threads", n, "--out", f, *extra])
                if r["rc"] != 0:
                    hashes[n] = {"error": r["stderr"][-1500:]}
                    continue
                hashes[n] = {k: v for k, v in hash_datasets(f).items() if "Ras Preprocess" not in k or "Flags" in k}
                f.unlink()
            same = hashes.get(1) == hashes.get(8) and "error" not in hashes.get(1, {})
            inv[stage] = {"threads": [1, 8], "identical": same,
                          "differing": sorted(k for k in hashes.get(1, {}) if hashes.get(8, {}).get(k) != hashes[1][k])}
        rep["thread_invariance"] = inv
        save()
    print(json.dumps(strip(rep), indent=1, default=str)[:20000])


def bench(oracle: Path, out: Path, threads: list[int], repeats: int, stages: set[str], sort: str,
          retries: int, cache_mib: int | None = None, label: str = "", units: str | None = None,
          dump: Path | None = None) -> None:
    import shutil
    cache = ["--cache-mib", cache_mib] if cache_mib else []
    out.mkdir(parents=True, exist_ok=True)
    jl = out / "bench.jsonl"
    dump = dump or out / "stage3-dump"
    scratch = out / "scratch"
    scratch.mkdir(exist_ok=True)
    meta = {"binary": label or str(CLI.parent), "input_volume": volume_of(oracle), "oracle": str(oracle)}

    def clean():
        for f in scratch.iterdir():
            if f.is_dir():
                shutil.rmtree(f, ignore_errors=True)
            else:
                f.unlink(missing_ok=True)

    def record(rec):
        rec.update(meta)
        with jl.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, default=str) + "\n")

    def timed(stage, n, cmd, parse):
        for attempt in range(1, retries + 2):
            clean()
            r = sh(cmd, monitor=True)
            clean()
            rec = {"stage": stage, "threads": n, "attempt": attempt, "rc": r["rc"], "wall_s": r["wall_s"],
                   "peak_working_set_mib": r.get("peak_working_set_mib"),
                   "load": r["load"], "contended": r["contended"], "stderr": r["stderr"][-800:],
                   "other_load": r["load"]["other_load_cpus"], "gate": r["load"]["quiet_gate"]}
            if r["rc"] == 0:
                try:
                    rec.update(parse(r))
                except Exception as e:  # keep the raw record
                    rec["parse_error"] = repr(e)
            record(rec)
            print(f"{stage} t={n} attempt={attempt} wall={r['wall_s']:.2f} "
                  f"{ {k: v for k, v in rec.items() if k.endswith('_s') and k != 'wall_s'} } "
                  f"other_load={r['load']['other_load_cpus']} contended={r['contended']}", flush=True)
            if not r["contended"] or r["rc"] != 0:
                return
            if GATE is not None and not (r["load"]["quiet_gate"] or {}).get("quiet", True):
                print(f"{stage} t={n}: quiet gate timed out; recorded as contended, not retried", flush=True)
                return

    def geo(d):
        v = [a.get("geometry_read_seconds") for a in d["areas"]]
        return sum(v) if all(x is not None for x in v) else None

    def p_stage1(r):
        d = json.loads(r["stdout"])
        return {"terrain_open_s": sum(a["terrain_open_seconds"] for a in d["areas"]),
                "loop_s": sum(a["run_seconds"][-1] for a in d["areas"]), "total_s": d["total_seconds"],
                "geometry_read_s": geo(d)}

    def p_stage4(r):
        d = json.loads(r["stdout"])
        return {"terrain_open_s": sum(a["terrain_open_seconds"] for a in d["areas"]),
                "loop_s": sum(a["cell_loop_seconds"][-1] for a in d["areas"]), "total_s": d["total_seconds"],
                "geometry_read_s": geo(d)}

    def p_all(r):
        d = json.loads(r["stdout"])
        secs: dict = {}
        for a in d["areas"]:
            for k, v in a["seconds"].items():
                secs[k] = secs.get(k, 0.0) + v
        decodes = sum(s["fast_tiles"] + s["terrio_tiles"] for a in d["areas"] for s in a["terrain_io"]["sources"])
        s1_decodes = sum(s.get("fast_decoded_tiles", 0) + s.get("terrio_decoded_tiles", 0)
                         for a in d["areas"] for s in a["stage1"]["sources"])
        sweep = [a.get("sweep") for a in d["areas"] if a.get("sweep")]
        return {"stages_s": secs, "loop_s": d["total_seconds"], "total_s": d["total_seconds"],
                "terrain_open_s": secs.get("terrain_open"), "geometry_read_s": secs.get("geometry_read"),
                "tile_decodes": decodes, "stage1_tile_decodes": s1_decodes or None,
                "sweep": [{k: v for k, v in w.items() if k != "cache"} for w in sweep] or None}

    def p_stage2(r):
        lines = [json.loads(l) for l in r["stdout"].splitlines() if l.strip().startswith("{")]
        d = lines[-1]
        t = {k: v for k, v in d.items() if isinstance(v, (int, float))}
        return {"stage2": t, "loop_s": t["total"]}

    uni = ["--units", units] if units else []
    for n in threads:
        for i in range(repeats):
            if "1" in stages:
                timed("stage1", n, [CLI, "stage1", oracle, "--out", scratch / "s1.hdf", "--threads", n,
                                    "--sort", sort], p_stage1)
            if "2" in stages:
                for mode in ("corrected", "native"):
                    timed(f"stage2-{mode}", n, [EX / "stage2_bench.exe", oracle, "--mode", mode, "--threads", n,
                                                "--repeats", 1], p_stage2)
            if "4" in stages:
                timed("stage4", n, [CLI, "stage4", oracle, "--out", scratch / "s4.hdf", "--threads", n, *cache],
                      p_stage4)
            if "all" in stages:
                timed("all", n, [CLI, "all", oracle, "--out", scratch / "bundle", "--threads", n, "--sort", sort,
                                 *uni, *cache], p_all)
    if "3" in stages and dump.exists():
        for i in range(repeats):
            r = sh([EX / "stage3_bench.exe", dump, "--threads", ",".join(map(str, threads)), "--repeats", 3],
                   monitor=True)
            rec = {"stage": "stage3", "rc": r["rc"], "load": r["load"], "contended": r["contended"],
                   "stdout": r["stdout"][-6000:], "stderr": r["stderr"][-800:]}
            record(rec)
            print("stage3", r["rc"], r["stdout"][-1500:], flush=True)
    print(f"bench done: {jl}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("parity")
    a.add_argument("oracle", type=Path)
    a.add_argument("out", type=Path)
    a.add_argument("--sort", default="legacy", choices=["legacy", "introsort"])
    a.add_argument("--skip", default="", help="comma list of 1,1x,2,3,4,inv")
    a.add_argument("--units", default=None)
    b = sub.add_parser("bench")
    b.add_argument("oracle", type=Path)
    b.add_argument("out", type=Path)
    b.add_argument("--threads", default="1,2,4,8")
    b.add_argument("--repeats", type=int, default=3)
    b.add_argument("--stages", default="1,2,3,4")
    b.add_argument("--sort", default="legacy", choices=["legacy", "introsort"])
    b.add_argument("--retries", type=int, default=0)
    b.add_argument("--cache-mib", type=int, default=None, help="Stage 4 tile cache (default: CLI default, 1 GiB)")
    b.add_argument("--bin-dir", type=Path, default=None, help="directory of ras-preprocess.exe and the examples")
    b.add_argument("--label", default="", help="binary label recorded with every measurement")
    b.add_argument("--units", default=None, choices=["si", "us", "root"], help="Stage 3 constant for `all` (default: us in native mode)")
    b.add_argument("--dump", type=Path, default=None, help="Stage 3 dump folder (default <out>/stage3-dump)")
    b.add_argument("--gate-cpus", type=float, default=None,
                   help="quiet gate: wait before each timed run until other load < this many CPUs")
    b.add_argument("--gate-hold", type=float, default=120.0, help="quiet gate window, seconds")
    b.add_argument("--gate-max-wait", type=float, default=4 * 3600.0, help="quiet gate bound, seconds")
    args = ap.parse_args()
    if args.cmd == "parity":
        parity(args.oracle, args.out, args.sort, set(filter(None, args.skip.split(","))), args.units)
    else:
        if args.bin_dir:
            use_bin_dir(args.bin_dir)
        if args.gate_cpus is not None:
            global GATE
            GATE = {"max_other_cpus": args.gate_cpus, "hold_s": args.gate_hold, "max_wait_s": args.gate_max_wait}
        bench(args.oracle, args.out, [int(t) for t in args.threads.split(",")], args.repeats,
              set(args.stages.split(",")), args.sort, args.retries, args.cache_mib, args.label, args.units,
              args.dump)


if __name__ == "__main__":
    main()
