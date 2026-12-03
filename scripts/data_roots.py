"""Shared data locations for the fast-preprocess scripts, and the local-staging guard.

* ``ORACLE_ROOT``: the HEC-RAS 7.0.1 native oracle copies (the workstream J ``validation\\m``
  cases), from ``FAST_PREPROCESS_ORACLE_ROOT``; default the NAS copy
  `a local work folder` (moved from
  `a local work folder` on 2026-11-28). Treat it as read-only.
* ``LOCAL_ROOT``: local scratch for staged copies, from ``FAST_PREPROCESS_LOCAL_ROOT``; default
  `a local work folder`.

HEC-RAS must never run in a tree on a network share (``AGENTS.md``). A script that runs a native
recompute or writes beside an oracle calls ``require_local`` on its working folder, and stages a
local copy of an oracle case with ``stage_tree`` first.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

DEFAULT_ORACLE_ROOT = r"a local work folder"
DEFAULT_LOCAL_ROOT = r"a local work folder"


def oracle_root() -> Path:
    return Path(os.environ.get("FAST_PREPROCESS_ORACLE_ROOT") or DEFAULT_ORACLE_ROOT)


def local_root() -> Path:
    return Path(os.environ.get("FAST_PREPROCESS_LOCAL_ROOT") or DEFAULT_LOCAL_ROOT)


ORACLE_ROOT = oracle_root()
LOCAL_ROOT = local_root()


def oracle(*parts: str) -> Path:
    """``ORACLE_ROOT`` joined with ``parts`` (e.g. ``oracle("be-g03", "src", "x.oracle.hdf")``)."""
    return ORACLE_ROOT.joinpath(*parts)


def is_network_path(p: Path | str) -> bool:
    """True for a UNC path or a mapped network drive (Windows ``DRIVE_REMOTE``)."""
    s = str(Path(p).absolute())
    if s.startswith(("\\\\", "//")):
        return True
    if sys.platform == "win32" and len(s) >= 2 and s[1] == ":":
        import ctypes
        return ctypes.windll.kernel32.GetDriveTypeW(f"{s[0]}:\\") == 4  # DRIVE_REMOTE
    return False


def require_local(p: Path | str, what: str = "working folder") -> Path:
    """Raise unless ``p`` is on a local disk; returns it as a ``Path``."""
    p = Path(p)
    if is_network_path(p):
        raise SystemExit(
            f"refusing: {what} {p} is on a network share. HEC-RAS-active and written trees must be local; "
            f"stage a copy under {LOCAL_ROOT} (FAST_PREPROCESS_LOCAL_ROOT) first.")
    return p


def stage_tree(src: Path | str, dst: Path | str, exclude_dirs: list[str] | tuple[str, ...] = (),
               exclude_files: list[str] | tuple[str, ...] = (), min_free_gb: float = 20.0) -> dict:
    """Copy the folder ``src`` to the local folder ``dst`` with robocopy (``/E``; ``src`` is only read).

    ``exclude_dirs`` / ``exclude_files`` are robocopy ``/XD`` / ``/XF`` names or wildcards. Refuses a
    network ``dst``, and refuses when copying all of ``src`` (excluded files included, so the check is
    conservative) would leave less than ``min_free_gb`` free on ``dst``'s drive.
    """
    src, dst = Path(src), require_local(dst, "staging destination")
    if not src.is_dir():
        raise FileNotFoundError(src)
    need = sum(f.stat().st_size for f in src.rglob("*") if f.is_file())
    anchor = next(q for q in [dst, *dst.parents] if q.exists())
    free = shutil.disk_usage(anchor).free
    if free - need < min_free_gb * 1e9:
        raise SystemExit(f"refusing: staging {need / 1e9:.1f} GB to {dst} would leave "
                         f"{(free - need) / 1e9:.1f} GB free (< {min_free_gb} GB)")
    dst.mkdir(parents=True, exist_ok=True)
    cmd = ["robocopy", str(src), str(dst), "/E", "/COPY:DAT", "/DCOPY:T", "/R:1", "/W:1",
           "/NFL", "/NDL", "/NP", "/MT:8"]
    if exclude_dirs:
        cmd += ["/XD", *exclude_dirs]
    if exclude_files:
        cmd += ["/XF", *exclude_files]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode >= 8:
        raise RuntimeError(f"robocopy {src} -> {dst} failed rc={r.returncode}\n{r.stdout[-3000:]}\n{r.stderr}")
    return {"source": str(src), "dest": str(dst), "bytes": need, "robocopy_rc": r.returncode}
