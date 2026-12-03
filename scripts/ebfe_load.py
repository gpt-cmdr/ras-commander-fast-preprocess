"""Host-load sampling for workstream G benchmarks.

`LoadMonitor` samples, every `interval` seconds, the whole-host CPU busy fraction and the CPU
time of an "own" process tree (the benchmark's children, or a given PID). Contention is the
host busy CPU time that the own tree did not use, expressed in logical CPUs. It also records
which other processes used the most CPU, so that a HEC-RAS run from another agent
(`Ras.exe`, `RasProcess.exe`, `RasUnsteady.exe`, a pythonnet worker) is visible.

    with LoadMonitor(own=psutil.Process()) as mon:
        ...timed work...
    mon.summary()   # dict, JSON-serialisable
"""

from __future__ import annotations

import os
import statistics
import threading
import time

import psutil

HEC_NAMES = ("ras.exe", "rasprocess.exe", "rasunsteady.exe", "rasmapper.exe", "ras_mapper.exe",
             "rasgeomprep.exe", "rassteady.exe")


def _busy(t) -> float:
    return sum(getattr(t, k, 0.0) for k in t._fields if k not in ("idle", "iowait"))


def _tree(proc: psutil.Process) -> list[psutil.Process]:
    try:
        return [proc] + proc.children(recursive=True)
    except psutil.Error:
        return [proc]


def snapshot_top(window: float = 1.0, exclude: set[int] | None = None, n: int = 6) -> list[dict]:
    """Top CPU consumers over a short window (excluding `exclude` PIDs)."""
    exclude = exclude or set()
    procs = {}
    for p in psutil.process_iter(["pid", "name"]):
        if p.pid in exclude or p.pid == 0:
            continue
        try:
            procs[p.pid] = (p, p.cpu_times())
        except psutil.Error:
            pass
    time.sleep(window)
    out = []
    for pid, (p, t0) in procs.items():
        try:
            t1 = p.cpu_times()
            out.append({"pid": pid, "name": p.info["name"],
                        "cpus": round((t1.user + t1.system - t0.user - t0.system) / window, 3)})
        except psutil.Error:
            pass
    out.sort(key=lambda r: -r["cpus"])
    return out[:n]


class LoadMonitor:
    def __init__(self, own: psutil.Process | None = None, interval: float = 0.5,
                 include_self: bool = False):
        self.own = own or psutil.Process()
        self.include_self = include_self
        self.interval = interval
        self.samples: list[float] = []
        self.hec_seen: dict[int, str] = {}
        self._stop = threading.Event()
        self._own_cpu: dict[int, float] = {}
        self._self_pid = os.getpid()

    def _own_cpu_now(self) -> float:
        for p in _tree(self.own):
            if p.pid == self._self_pid and not self.include_self:
                continue
            try:
                t = p.cpu_times()
                self._own_cpu[p.pid] = max(self._own_cpu.get(p.pid, 0.0), t.user + t.system)
            except psutil.Error:
                pass
        return sum(self._own_cpu.values())

    def _loop(self) -> None:
        last = psutil.cpu_times()
        while not self._stop.wait(self.interval):
            now = psutil.cpu_times()
            busy = _busy(now) - _busy(last)
            total = busy + (now.idle - last.idle)
            self.samples.append(busy / total if total > 0 else 0.0)
            last = now
            self._own_cpu_now()
            if len(self.samples) % 10 == 1:
                own = {p.pid for p in _tree(self.own)}
                for p in psutil.process_iter(["pid", "name"]):
                    nm = (p.info["name"] or "").lower()
                    if p.pid not in own and nm in HEC_NAMES:
                        self.hec_seen[p.pid] = p.info["name"]

    def __enter__(self):
        own = {p.pid for p in _tree(self.own)}
        self.before_top = snapshot_top(0.5, exclude=own)
        self._own_start = self._own_cpu_now()
        self._busy_start = _busy(psutil.cpu_times())
        self._t0 = time.perf_counter()
        self._thread = threading.Thread(target=self._loop, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, *exc):
        self._stop.set()
        self._thread.join()
        self.wall = time.perf_counter() - self._t0
        self.own_cpu = self._own_cpu_now() - self._own_start
        self.host_busy_cpu = _busy(psutil.cpu_times()) - self._busy_start
        return False

    def summary(self) -> dict:
        ncpu = psutil.cpu_count() or 1
        other = max(0.0, self.host_busy_cpu - self.own_cpu)
        return {
            "logical_cpus": ncpu,
            "wall_s": round(self.wall, 3),
            "host_busy_mean_pct": round(100 * statistics.fmean(self.samples), 1) if self.samples else None,
            "host_busy_max_pct": round(100 * max(self.samples), 1) if self.samples else None,
            "own_cpu_s": round(self.own_cpu, 2),
            "other_cpu_s": round(other, 2),
            "other_load_cpus": round(other / self.wall, 3) if self.wall > 0 else None,
            "other_hec_processes_seen": sorted(set(self.hec_seen.values())),
            "top_other_before": self.before_top,
        }


def contended(summary: dict, threshold_cpus: float = 0.5) -> bool:
    """A timing is treated as contended when other processes used more than `threshold_cpus`
    logical CPUs on average, or another HEC-RAS process was seen."""
    return (summary.get("other_load_cpus") or 0) > threshold_cpus or bool(summary.get("other_hec_processes_seen"))


def other_hec_processes(exclude: set[int] | None = None) -> list[str]:
    """Names of HEC-RAS engine processes not in `exclude`."""
    exclude = exclude or set()
    out = []
    for p in psutil.process_iter(["pid", "name"]):
        nm = (p.info["name"] or "").lower()
        if p.pid not in exclude and nm in HEC_NAMES:
            out.append(p.info["name"])
    return sorted(set(out))


def wait_for_quiet(max_other_cpus: float = 0.5, hold_s: float = 120.0, max_wait_s: float = 6 * 3600.0,
                   sample_s: float = 10.0, own: psutil.Process | None = None, log=None) -> dict:
    """Block until other load stays low, before a timed run (workstream I).

    Every `sample_s` seconds the host busy CPU time, less the CPU used by the `own` process tree
    (default: this process and its children), is converted to logical CPUs. The host is quiet when
    the mean over the last `hold_s` seconds is below `max_other_cpus`, no sample in that window
    exceeds ``2 * max_other_cpus + 0.5`` CPUs. Other HEC-RAS processes are recorded but do not
    block by themselves: an idle GUI uses no CPU, and a busy engine already shows in the load. The wait
    is bounded by `max_wait_s`; the returned record says whether the host quieted, how long the wait
    took and the other load over the final window, so a run after a timed-out wait can be marked
    contended rather than discarded silently.
    """
    own = own or psutil.Process()
    need = max(1, int(round(hold_s / sample_s)))
    window: list[float] = []
    t0 = time.perf_counter()
    last_log = t0
    own_cpu: dict[int, float] = {}

    def own_now() -> float:
        for p in _tree(own):
            try:
                t = p.cpu_times()
                own_cpu[p.pid] = max(own_cpu.get(p.pid, 0.0), t.user + t.system)
            except psutil.Error:
                pass
        return sum(own_cpu.values())

    last_busy, last_own, last_t = _busy(psutil.cpu_times()), own_now(), time.perf_counter()
    hec: list[str] = []
    while True:
        time.sleep(sample_s)
        busy, mine, now = _busy(psutil.cpu_times()), own_now(), time.perf_counter()
        other = max(0.0, (busy - last_busy) - (mine - last_own)) / max(now - last_t, 1e-6)
        last_busy, last_own, last_t = busy, mine, now
        window = (window + [other])[-need:]
        hec = other_hec_processes({p.pid for p in _tree(own)})
        waited = now - t0
        quiet = (len(window) == need and statistics.fmean(window) < max_other_cpus
                 and max(window) <= 2 * max_other_cpus + 0.5)
        if log and (now - last_log >= 600 or quiet):
            log(f"quiet gate: waited {waited / 60:.1f} min, window mean "
                f"{statistics.fmean(window):.2f} CPUs, hec={hec}, quiet={quiet}")
            last_log = now
        if quiet or waited >= max_wait_s:
            return {"quiet": quiet, "waited_s": round(waited, 1), "hold_s": hold_s,
                    "max_other_cpus": max_other_cpus,
                    "window_other_cpus_mean": round(statistics.fmean(window), 3),
                    "window_other_cpus_max": round(max(window), 3), "other_hec_processes": hec,
                    "top_other_at_end": None if quiet else snapshot_top(1.0, exclude={p.pid for p in _tree(own)})}
