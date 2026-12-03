"""Run one command and record wall time, CPU, process I/O counters, peak memory and host load.

    python scripts/run_probe.py --label L --jsonl out.jsonl [--cache cold|warm|unknown] -- <cmd...>

The child's I/O counters (Windows: requested read/write bytes and calls, including reads served
from the file cache) and peak working set are sampled every 50 ms; the last sample before exit is
recorded, so the very end of the run may be missed. The child's stdout is parsed as JSON when it
is JSON and stored under ``report``. Host load is the CPU used by other processes during the
run (``scripts/ebfe_load.py``).
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

import psutil

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ebfe_load import LoadMonitor, contended  # noqa: E402


def run(cmd: list[str], label: str, cache: str, env: dict | None = None) -> dict:
    t0 = time.perf_counter()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                            encoding="utf-8", errors="replace", env=env)
    ps = psutil.Process(proc.pid)
    last = {"io": None, "peak_wset": 0}
    stop = threading.Event()

    def sample():
        while not stop.is_set():
            try:
                last["io"] = ps.io_counters()
                mi = ps.memory_info()
                last["peak_wset"] = max(last["peak_wset"], getattr(mi, "peak_wset", mi.rss))
            except psutil.Error:
                return
            time.sleep(0.05)

    th = threading.Thread(target=sample, daemon=True)
    with LoadMonitor(own=ps, include_self=True) as mon:
        th.start()
        out, err = proc.communicate()
        stop.set()
    wall = time.perf_counter() - t0
    th.join(1)
    io = last["io"]
    rec = {"label": label, "cache": cache, "cmd": cmd, "rc": proc.returncode, "wall_s": round(wall, 3),
           "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
           "io": ({"read_count": io.read_count, "read_bytes": io.read_bytes, "write_count": io.write_count,
                   "write_bytes": io.write_bytes} if io else None),
           "peak_working_set_mib": round(last["peak_wset"] / 2**20, 1),
           "load": mon.summary(), "contended": None, "stderr": err[-3000:]}
    rec["contended"] = contended(rec["load"])
    try:
        rec["report"] = json.loads(out)
    except json.JSONDecodeError:
        rec["stdout_tail"] = out[-3000:]
    return rec


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--jsonl", type=Path, required=True)
    ap.add_argument("--cache", default="unknown", choices=["cold", "warm", "unknown"])
    ap.add_argument("cmd", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
    rec = run(cmd, a.label, a.cache)
    a.jsonl.parent.mkdir(parents=True, exist_ok=True)
    with a.jsonl.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, default=str) + "\n")
    rep = rec.get("report") or {}
    opens = [x.get("terrain_open_seconds") for x in rep.get("areas", [])] if isinstance(rep, dict) else []
    print(json.dumps({k: rec[k] for k in ("label", "cache", "rc", "wall_s", "io", "peak_working_set_mib")}
                     | {"terrain_open_s": opens, "other_load_cpus": rec["load"].get("other_load_cpus"),
                        "contended": rec["contended"]}))
    return rec["rc"]


if __name__ == "__main__":
    raise SystemExit(main())
