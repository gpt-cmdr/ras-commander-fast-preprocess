"""Measure device read throughput of a file, bypassing the Windows file cache.

Opens the file with FILE_FLAG_NO_BUFFERING so every read goes to the device
(local virtual disk or SMB server), then reports:

* sequential throughput with large requests (default 8 MiB),
* random-read throughput and latency for small aligned requests (default 64 KiB,
  roughly one compressed 256x256 terrain tile),
* the same random pattern through the normal cached path, for comparison.

Usage::

    python scripts/io_probe.py <file> [--seq-mib 2048] [--rand-n 400] [--rand-kib 64] [--json out.json]

Read-only: the file is opened with GENERIC_READ and shared read/write access.
"""
from __future__ import annotations

import argparse
import ctypes
import json
import mmap
import os
import random
import statistics
import sys
import time
from ctypes import wintypes
from pathlib import Path

GENERIC_READ = 0x80000000
FILE_SHARE_READ = 0x1
FILE_SHARE_WRITE = 0x2
OPEN_EXISTING = 3
FILE_FLAG_NO_BUFFERING = 0x20000000
FILE_FLAG_SEQUENTIAL_SCAN = 0x08000000
FILE_FLAG_RANDOM_ACCESS = 0x10000000
INVALID_HANDLE_VALUE = ctypes.c_void_p(-1).value
SECTOR = 4096

k32 = ctypes.WinDLL("kernel32", use_last_error=True)
k32.CreateFileW.restype = wintypes.HANDLE
k32.CreateFileW.argtypes = [wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, ctypes.c_void_p,
                            wintypes.DWORD, wintypes.DWORD, wintypes.HANDLE]
k32.ReadFile.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD,
                         ctypes.POINTER(wintypes.DWORD), ctypes.c_void_p]
k32.SetFilePointerEx.argtypes = [wintypes.HANDLE, ctypes.c_longlong,
                                 ctypes.POINTER(ctypes.c_longlong), wintypes.DWORD]
k32.CloseHandle.argtypes = [wintypes.HANDLE]


def _open(path: Path, flags: int) -> int:
    h = k32.CreateFileW(str(path), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, None,
                        OPEN_EXISTING, flags, None)
    if h == INVALID_HANDLE_VALUE or h is None:
        raise OSError(ctypes.get_last_error(), f"CreateFileW failed: {path}")
    return h


def _read_at(h: int, buf, offset: int, n: int) -> int:
    k32.SetFilePointerEx(h, offset, None, 0)
    got = wintypes.DWORD(0)
    if not k32.ReadFile(h, ctypes.addressof(buf), n, ctypes.byref(got), None):
        raise OSError(ctypes.get_last_error(), "ReadFile failed")
    return got.value


def probe(path: Path, seq_mib: int, rand_n: int, rand_kib: int, seed: int) -> dict:
    size = path.stat().st_size
    out: dict = {"file": str(path), "size_bytes": size, "drive": path.drive}

    # Sequential, unbuffered.
    req = 8 << 20
    mm = mmap.mmap(-1, req)  # page-aligned anonymous buffer
    buf = (ctypes.c_char * req).from_buffer(mm)
    h = _open(path, FILE_FLAG_NO_BUFFERING | FILE_FLAG_SEQUENTIAL_SCAN)
    total = min(size // SECTOR * SECTOR, seq_mib << 20)
    t0 = time.perf_counter()
    off = 0
    while off < total:
        n = min(req, total - off)
        n = (n + SECTOR - 1) // SECTOR * SECTOR
        got = _read_at(h, buf, off, n)
        if got == 0:
            break
        off += got
    dt = time.perf_counter() - t0
    k32.CloseHandle(h)
    out["seq_unbuffered"] = {"bytes": off, "seconds": round(dt, 4), "mib_s": round(off / dt / 2**20, 1),
                             "request_mib": req >> 20}

    # Random, unbuffered and cached.
    rnd = random.Random(seed)
    rb = rand_kib << 10
    offsets = [rnd.randrange(0, max(1, (size - rb) // SECTOR)) * SECTOR for _ in range(rand_n)]
    for label, flags in (("rand_unbuffered", FILE_FLAG_NO_BUFFERING | FILE_FLAG_RANDOM_ACCESS),
                         ("rand_cached", FILE_FLAG_RANDOM_ACCESS)):
        h = _open(path, flags)
        lat = []
        t0 = time.perf_counter()
        for o in offsets:
            t = time.perf_counter()
            _read_at(h, buf, o, rb)
            lat.append(time.perf_counter() - t)
        dt = time.perf_counter() - t0
        k32.CloseHandle(h)
        out[label] = {"requests": rand_n, "request_kib": rand_kib, "seconds": round(dt, 4),
                      "iops": round(rand_n / dt, 1), "mib_s": round(rand_n * rb / dt / 2**20, 1),
                      "lat_ms_median": round(statistics.median(lat) * 1e3, 3),
                      "lat_ms_p95": round(sorted(lat)[int(0.95 * len(lat)) - 1] * 1e3, 3)}
    del buf
    mm.close()
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--seq-mib", type=int, default=2048)
    ap.add_argument("--rand-n", type=int, default=400)
    ap.add_argument("--rand-kib", type=int, default=64)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--json", type=Path)
    a = ap.parse_args()
    res = []
    for f in a.files:
        r = probe(f, a.seq_mib, a.rand_n, a.rand_kib, a.seed)
        r["cpu_count"] = os.cpu_count()
        print(json.dumps(r))
        sys.stdout.flush()
        res.append(r)
    if a.json:
        a.json.parent.mkdir(parents=True, exist_ok=True)
        a.json.write_text(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
