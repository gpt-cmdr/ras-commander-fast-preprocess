"""Benchmark the native Mapper property-table pass on verified disposable copies."""

import argparse
import json
import logging
import re
import shutil
import threading
import time
from pathlib import Path
from unittest.mock import patch

import psutil

from oracle import capture

PHASE_LINE = re.compile(r"(?:LAYER=)?([^\r\n]*?)\s*:?\s*(\d+\.\d+) sec(?: \([^\n]*\))?$")


class NativeLog(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines = []

    def emit(self, record):
        for line in record.getMessage().splitlines():
            if line.startswith("LAYER=") or "tables complete" in line:
                self.lines.append(line)


def monitor(stop, stats):
    parent = psutil.Process()
    cpu_times = {}
    thread_times = {}
    while not stop.wait(0.075):
        children = parent.children(recursive=True)
        for child in children:
            try:
                totals = child.cpu_times()
                cpu_times[child.pid] = totals.user + totals.system
                if child.pid not in thread_times:
                    thread_times[child.pid] = {}
                previous = thread_times[child.pid]
                current = {t.id: t.user_time + t.system_time for t in child.threads()}
                active = sum(value > previous[tid] for tid, value in current.items()
                             if tid in previous)
                stats["peak_active_child_threads"] = max(stats["peak_active_child_threads"],
                                                         active)
                stats["peak_child_thread_count"] = max(stats["peak_child_thread_count"],
                                                        len(current))
                thread_times[child.pid] = current
                stats["peak_child_working_set_bytes"] = max(
                    stats["peak_child_working_set_bytes"], child.memory_info().rss)
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                continue
    stats["sampled_child_cpu_seconds"] = sum(cpu_times.values())


def stage(source, destination, expected, support=()):
    destination.mkdir()
    name = expected["file"]
    stem = Path(name).stem.rsplit(".", 1)[0]
    dependencies = [Path(relative) for relative in expected["dependencies"]]
    for relative in sorted(set(dependencies + [Path(name), Path(name).with_suffix(""),
                                               Path(stem + ".prj"), Path(stem + ".rasmap")])):
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source / relative, target)
    # Support files the manifest does not track (e.g. a virtual layer's inputs). They are copied
    # verbatim; without them RAS Mapper blocks on a "Could not find required data file" dialog.
    for relative in support:
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source / relative, target)
    for directory in {dep.parent for dep in dependencies}:
        for vrt in (source / directory).glob("*.vrt"):
            shutil.copy2(vrt, destination / directory / vrt.name)
    return destination / (stem + ".prj"), destination / name, dependencies


def benchmark(source, destination, expected, version, limit, support=()):
    from ras_commander import RasMap
    from ras_commander import _native_worker_environment

    project, geometry, dependencies = stage(source, destination, expected, support)
    before = capture(geometry, dependencies)
    if before != expected:
        raise ValueError(f"Staged inputs do not match the archived oracle: {destination}")

    build_environment = _native_worker_environment.worker_environment
    applied = {}

    def select_environment(_default):
        env = build_environment(limit)
        applied.update({key: value for key, value in env.items()
                        if key.casefold().startswith("complus_threadpool_forc")})
        return env

    table_logger = logging.getLogger("ras_commander._landcover_native")
    handler = NativeLog()
    previous_handlers = table_logger.handlers[:]
    previous_propagate = table_logger.propagate
    table_logger.handlers = [handler]
    table_logger.propagate = False
    stop = threading.Event()
    stats = {"peak_active_child_threads": 0, "peak_child_thread_count": 0,
             "peak_child_working_set_bytes": 0}
    sampler = threading.Thread(target=monitor, args=(stop, stats), daemon=True)
    sampler.start()
    start = time.perf_counter()
    try:
        with patch.object(_native_worker_environment, "worker_environment", select_environment):
            RasMap.recompute_property_tables(project, geometry.with_suffix(""),
                                             hecras_version=version)
        seconds = time.perf_counter() - start
    finally:
        stop.set()
        sampler.join()
        table_logger.handlers = previous_handlers
        table_logger.propagate = previous_propagate

    after = capture(geometry, dependencies)
    phases = {}
    for line in handler.lines:
        match = PHASE_LINE.search(line)
        if match:
            phases[match.group(1).strip()] = float(match.group(2))
    if len(applied) != 2 or not any("tables complete" in label for label in phases):
        raise RuntimeError(f"Missing worker controls or native timing: {handler.lines}")
    changed_datasets = {}
    for area, old in before["areas"].items():
        left = old["datasets"]
        right = after["areas"][area]["datasets"]
        changed = sorted(name for name in left.keys() | right.keys()
                         if left.get(name) != right.get(name))
        if changed:
            changed_datasets[area] = changed
    if (before["dependencies"] != after["dependencies"]
            or before["geometry_text_sha256"] != after["geometry_text_sha256"]):
        raise ValueError("Native pass modified an input dependency.")
    return {
        "limit": limit, "environment": applied, "wall_seconds": seconds,
        "native_phase_seconds": phases, "sampling": stats,
        "input_sha256": before["file_sha256"], "result_sha256": after["file_sha256"],
        "result_datasets": {area: {key: item["sha256"] for key, item in value["datasets"].items()}
                            for area, value in after["areas"].items()},
        "changed_dataset_records": changed_datasets,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_directory", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("workspace", type=Path, help="New disposable workspace")
    parser.add_argument("--version", default="7.0.1")
    parser.add_argument("--limits", nargs="+", type=int, default=[1, 8, 4, 2, 2, 4, 8, 1])
    parser.add_argument("--support", nargs="*", type=Path, default=[],
                        help="Extra input files (relative to the source) to stage untracked")
    args = parser.parse_args()
    if any(limit < 1 for limit in args.limits):
        parser.error("Worker limits must be positive")
    expected = json.loads(args.manifest.read_text(encoding="utf-8"))
    args.workspace.mkdir()
    with (args.workspace / "results.jsonl").open("x", encoding="utf-8") as output:
        for index, limit in enumerate(args.limits, start=1):
            result = benchmark(args.source_directory, args.workspace / f"run-{index}-{limit}",
                               expected, args.version, limit, args.support)
            output.write(json.dumps(result) + "\n")
            output.flush()
            print(f"workers={limit} wall={result['wall_seconds']:.2f}s "
                  f"phases={result['native_phase_seconds']} "
                  f"cpu={result['sampling']['sampled_child_cpu_seconds']:.2f}s "
                  f"changed={result['changed_dataset_records']}", flush=True)


if __name__ == "__main__":
    main()
