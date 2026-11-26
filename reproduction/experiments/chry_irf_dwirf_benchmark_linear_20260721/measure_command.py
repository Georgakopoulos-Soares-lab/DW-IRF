#!/usr/bin/env python3
"""Run one command and write wait4 runtime/RSS metadata as JSON."""
from __future__ import annotations

import argparse
import json
import os
import resource
import signal
import sys
import time
from pathlib import Path


def decode_status(status: int) -> int:
    if os.WIFEXITED(status):
        return os.WEXITSTATUS(status)
    if os.WIFSIGNALED(status):
        return 128 + os.WTERMSIG(status)
    return 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cwd", required=True, type=Path)
    parser.add_argument("--stdout", required=True, type=Path)
    parser.add_argument("--stderr", required=True, type=Path)
    parser.add_argument("--json", required=True, type=Path)
    parser.add_argument("--timeout-seconds", type=float, default=0.0)
    parser.add_argument("--max-address-space-mb", type=int, default=0)
    parser.add_argument("cmd", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    cmd = args.cmd[1:] if args.cmd and args.cmd[0] == "--" else args.cmd
    if not cmd:
        raise SystemExit("missing command")

    args.cwd = args.cwd.resolve()
    args.stdout = args.stdout.resolve()
    args.stderr = args.stderr.resolve()
    args.json = args.json.resolve()

    args.stdout.parent.mkdir(parents=True, exist_ok=True)
    args.stderr.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    start = time.time()
    pid = os.fork()
    if pid == 0:
        try:
            os.setsid()
            if args.max_address_space_mb > 0:
                limit = args.max_address_space_mb * 1024 * 1024
                resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
            os.chdir(args.cwd)
            with args.stdout.open("wb") as out, args.stderr.open("wb") as err:
                os.dup2(out.fileno(), 1)
                os.dup2(err.fileno(), 2)
                os.execvpe(cmd[0], cmd, os.environ.copy())
        except Exception as exc:
            os.write(2, f"measure_command child exec failed: {exc!r}\n".encode())
            os._exit(127)

    timed_out = False
    deadline = start + args.timeout_seconds if args.timeout_seconds > 0 else None
    while True:
        try:
            waited_pid, status, usage = os.wait4(pid, os.WNOHANG)
        except ChildProcessError:
            waited_pid, status, usage = pid, 1, resource.getrusage(resource.RUSAGE_CHILDREN)
        if waited_pid == pid:
            break
        if deadline is not None and time.time() >= deadline:
            timed_out = True
            try:
                os.killpg(pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            time.sleep(5)
            try:
                waited_pid, status, usage = os.wait4(pid, os.WNOHANG)
            except ChildProcessError:
                waited_pid, status, usage = pid, 128 + signal.SIGTERM, resource.getrusage(resource.RUSAGE_CHILDREN)
            if waited_pid != pid:
                try:
                    os.killpg(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                _, status, usage = os.wait4(pid, 0)
            break
        time.sleep(1)
    end = time.time()
    returncode = decode_status(status)
    if timed_out:
        returncode = 124
    peak_rss = int(usage.ru_maxrss)
    # macOS reports ru_maxrss in bytes; Linux reports KiB.
    if sys.platform == "darwin":
        peak_rss_bytes = peak_rss
        rss_units = "bytes"
    else:
        peak_rss_bytes = peak_rss * 1024
        rss_units = "KiB"
    data = {
        "command": cmd,
        "cwd": str(args.cwd),
        "returncode": returncode,
        "timed_out": timed_out,
        "timeout_seconds": args.timeout_seconds,
        "max_address_space_mb": args.max_address_space_mb,
        "runtime_seconds": end - start,
        "ru_utime_seconds": usage.ru_utime,
        "ru_stime_seconds": usage.ru_stime,
        "ru_maxrss_raw": peak_rss,
        "ru_maxrss_units": rss_units,
        "peak_rss_bytes": peak_rss_bytes,
        "peak_rss_mb": round(peak_rss_bytes / (1024 * 1024), 3),
    }
    args.json.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    if returncode >= 128:
        sig = returncode - 128
        if sig in {signal.SIGINT, signal.SIGTERM}:
            return returncode
    return returncode


if __name__ == "__main__":
    raise SystemExit(main())
