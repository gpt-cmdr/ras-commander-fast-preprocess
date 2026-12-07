"""Shared execution requirements for native bridge fixture capture."""

import argparse
import json
import os
from pathlib import Path
import time


MIN_NATIVE_WAIT_SECONDS = 10_800


def native_wait(value):
    seconds = int(value)
    if seconds < MIN_NATIVE_WAIT_SECONDS:
        raise argparse.ArgumentTypeError(f"native wait must be at least {MIN_NATIVE_WAIT_SECONDS} seconds")
    return seconds


def require_clb06_lease(ticket):
    """Check the live heartbeat registered by the CLB06 queue launcher."""
    if os.environ.get("COMPUTERNAME", "").upper().replace("-", "") != "CLB06":
        return
    launcher_pid = os.environ.get("RAS_GEOM_QUEUE_OWNER_PID")
    if not ticket or not launcher_pid:
        raise PermissionError("Run this fixture under the CLB06 native queue launcher with --native-queue-ticket")

    raw = Path(r"D:\CLB-Work\native.lock").read_text(encoding="utf-8-sig")
    lease = json.loads(raw) if raw.lstrip().startswith("{") else dict(
        line.split("=", 1) for line in raw.splitlines() if "=" in line
    )
    if lease.get("ticket") != ticket or str(lease.get("pid")) != launcher_pid:
        raise PermissionError("The native queue lease belongs to another ticket or launcher")
    heartbeat_name = lease.get("heartbeat_file")
    if not heartbeat_name:
        raise PermissionError("The native queue lease must register a heartbeat file")
    heartbeat = Path(heartbeat_name)
    if not heartbeat.is_file() or time.time() - heartbeat.stat().st_mtime > 60:
        raise PermissionError("The native queue heartbeat is missing or stale")
