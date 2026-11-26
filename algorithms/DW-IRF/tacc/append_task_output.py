#!/usr/bin/env python3
"""Atomically append one ephemeral D run to task-level compact outputs."""

from __future__ import annotations

import argparse
import errno
import fcntl
from pathlib import Path
import time


LOCK_RETRY_SECONDS = 120


def acquire_lock(lock) -> None:
    deadline = time.monotonic() + LOCK_RETRY_SECONDS
    delay = 0.1
    while True:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
            return
        except OSError as exc:
            if exc.errno not in {errno.EACCES, errno.EAGAIN, errno.EINTR, errno.ENOLCK}:
                raise
            if time.monotonic() >= deadline:
                raise TimeoutError(
                    f"could not acquire task append lock within {LOCK_RETRY_SECONDS}s"
                ) from exc
            time.sleep(delay)
            delay = min(delay * 1.5, 2.0)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lock", required=True, type=Path)
    parser.add_argument("--parsed-calls", required=True, type=Path)
    parser.add_argument("--task-calls", required=True, type=Path)
    parser.add_argument("--task-status", required=True, type=Path)
    parser.add_argument("--D", required=True, type=int)
    parser.add_argument("--runtime", required=True, type=float)
    parser.add_argument("--exit-code", required=True, type=int)
    parser.add_argument("--parsed-count", required=True, type=int)
    parser.add_argument("--hostname", required=True)
    parser.add_argument("--task-id", required=True)
    args = parser.parse_args()

    args.lock.parent.mkdir(parents=True, exist_ok=True)
    with args.lock.open("a") as lock:
        acquire_lock(lock)
        # A scanner-side timeout resolves and writes the completed scan prefix,
        # so its already-reported IRs remain valid catalogue input.
        if args.parsed_calls.exists():
            with args.parsed_calls.open() as source, args.task_calls.open("a") as target:
                next(source, None)  # Task-level file already owns the header.
                for line in source:
                    target.write(line)
        with args.task_status.open("a") as status:
            status.write(
                f"{args.D}\t{args.runtime}\t{args.exit_code}\t{args.parsed_count}"
                f"\t{args.hostname}\t{args.task_id}\n"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
