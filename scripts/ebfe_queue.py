"""Serial benchmark queue for workstream G: wait for a quiet host, then run each step in order.

    python scripts/ebfe_queue.py <log> -- "<cmd 1>" "<cmd 2>" ...

Before each step the host must stay below --threshold % CPU for --window seconds (checked for
up to --max-wait seconds; the step then runs anyway and the log says so). Steps run serially.
"""
import argparse
import shlex
import subprocess
import sys
import time

import psutil


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("log")
    ap.add_argument("--threshold", type=float, default=30.0)
    ap.add_argument("--window", type=float, default=60.0)
    ap.add_argument("--max-wait", type=float, default=10800.0)
    ap.add_argument("--after-pid", type=int, default=None, help="wait for this process to exit first")
    ap.add_argument("steps", nargs="+")
    a = ap.parse_args()
    if a.after_pid:
        while psutil.pid_exists(a.after_pid):
            time.sleep(15)
    with open(a.log, "a", encoding="utf-8") as log:
        for step in a.steps:
            t0 = time.time()
            while True:
                busy = psutil.cpu_percent(interval=a.window)
                if busy < a.threshold or time.time() - t0 > a.max_wait:
                    break
            log.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} start (waited {time.time()-t0:.0f}s, busy {busy:.0f}%): {step}\n")
            log.flush()
            rc = subprocess.call(shlex.split(step, posix=False), stdout=log, stderr=subprocess.STDOUT)
            log.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} rc={rc}: {step}\n")
            log.flush()


if __name__ == "__main__":
    main()
