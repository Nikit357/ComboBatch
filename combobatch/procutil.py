"""Process clean-up for workers: kill a process tree, and exit a finished job hard.

ComboBatch 0.1.2 on a 20,000-sample run (plan h230 261215): after metric D1 ran out of
its per-column time budget, its loky pool survived ``shutdown(kill_workers=True)``. The
job wrote its sidecar, logged ``-> ok`` and then never exited, and its dispatcher waited
for it until the 7-day timeout. These helpers make sure a finished job ends and that a
supervisor's kill takes the whole tree, not only the parent.
"""

from __future__ import annotations

import logging
import os
import sys
from typing import NoReturn


def kill_pids(pids: set[int] | list[int], timeout_s: float = 30.0) -> None:
    """SIGKILL the given processes and wait up to ``timeout_s`` until they are gone."""
    import psutil

    procs = []
    for pid in pids:
        try:
            procs.append(psutil.Process(pid))
        except psutil.NoSuchProcess:
            continue
    for proc in procs:
        try:
            proc.kill()
        except psutil.NoSuchProcess:
            pass
    psutil.wait_procs(procs, timeout=timeout_s)


def kill_children() -> None:
    """SIGKILL every descendant of this process (loky workers, R helpers)."""
    import psutil

    try:
        children = psutil.Process().children(recursive=True)
    except psutil.Error:
        return
    kill_pids([child.pid for child in children], timeout_s=10.0)


def kill_tree(pid: int) -> int:
    """
    SIGKILL a process and all its descendants; return the parent's exit code.

    Children first, so none is re-parented to init and left running. Returns -9 when
    the parent was already gone or its code could not be collected.
    """
    import psutil

    try:
        parent = psutil.Process(pid)
        children = parent.children(recursive=True)
    except psutil.NoSuchProcess:
        return -9
    kill_pids([child.pid for child in children], timeout_s=10.0)
    try:
        parent.kill()
        code = parent.wait(timeout=60)
    except psutil.NoSuchProcess:
        code = None
    return -9 if code is None else code


def hard_exit(code: int) -> NoReturn:
    """
    Flush logging, stdout and stderr, kill the descendants, then ``os._exit(code)``.

    Skips ``atexit`` handlers and the join of non-daemon threads, which is where a
    finished job hung. Call it only after every output is written.
    """
    logging.shutdown()
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.flush()
        except (OSError, ValueError):
            pass
    kill_children()
    os._exit(code)
