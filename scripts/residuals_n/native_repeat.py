"""Workstream N: one native 7.0.1 Mapper recompute through RAS Commander, at a chosen managed
worker count, for repeat-run variance.

    python native_repeat.py <workers> <real_oracle.py args...>

`workers` is the value RAS Commander passes to `rasmapper_host_environment` for the property-table
worker (COMPlus_ThreadPool_ForceMin/MaxWorkerThreads): `api` keeps the library's own value (1),
an integer forces that count, `none` leaves the .NET thread pool at its defaults. The rest is
`scripts/terrain_mods_l/real_oracle.py` unchanged (RasMap.recompute_property_tables; Ras.exe and
RasProcess.exe are never called). `NATIVE_AFFINITY` (a mask such as 0x3) sets this process's CPU
affinity first; the worker process inherits it.
"""
from __future__ import annotations

import os
import runpy
import sys
from pathlib import Path
from unittest.mock import patch

import ras_commander._native_worker_environment as nwe

REAL_ORACLE = Path(__file__).resolve().parents[1] / "terrain_mods_l" / "real_oracle.py"


def main():
    workers = sys.argv[1]
    mask = os.environ.get("NATIVE_AFFINITY")
    if mask:
        import ctypes
        from ctypes import wintypes
        k = ctypes.windll.kernel32
        k.SetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.c_size_t]
        if not k.SetProcessAffinityMask(wintypes.HANDLE(-1), int(mask, 0)):
            raise SystemExit(f"SetProcessAffinityMask({mask}) failed")
    orig = nwe.rasmapper_host_environment
    seen = []

    def env(n):
        w = n if workers == "api" else (None if workers == "none" else int(workers))
        seen.append((n, w))
        return orig(w)

    sys.argv = [str(REAL_ORACLE)] + sys.argv[2:]
    print(f"native_repeat: workers={workers} pid={os.getpid()} affinity={_affinity()}", flush=True)
    with patch.object(nwe, "rasmapper_host_environment", env):
        runpy.run_path(str(REAL_ORACLE), run_name="__main__")
    print(f"native_repeat: worker environment calls (api value, used) = {seen}", flush=True)


def _affinity():
    try:
        import ctypes
        from ctypes import wintypes
        k = ctypes.windll.kernel32
        proc, sysm = ctypes.c_size_t(), ctypes.c_size_t()
        k.GetProcessAffinityMask(wintypes.HANDLE(-1), ctypes.byref(proc), ctypes.byref(sysm))
        return hex(proc.value)
    except Exception:  # noqa: BLE001
        return "?"


if __name__ == "__main__":
    main()
