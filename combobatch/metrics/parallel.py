"""Ordered, exact process parallelism for the slow metric loops (plan 261214).

Metric groups A, B and D spend almost all their time in Python loops whose iterations
are independent: one ANOVA per column, one block of DSC permutations, one CMS test per
sample, one KS test per (pair of levels, gene). :func:`ordered_map` runs such chunks in
fresh loky processes and returns their results **in the original order**, so every
mean, sum and BH correction sees exactly the list the serial loop built: the metric
values are bit-identical to the serial ones. Loky starts new interpreters instead of
forking, which an rpy2-embedded R in the parent requires.

Large arrays go through :func:`shared`: the parent saves them once as ``.npy`` files,
and every worker memory-maps them, so a 55,000-sample matrix is not pickled per task.
With one worker everything runs in-process, and the arrays are used as they are.
"""

from __future__ import annotations

import os
import tempfile
import time
from concurrent.futures import TimeoutError as FutureTimeout
from typing import Any, Callable, Sequence

import numpy as np

from combobatch.procutil import kill_pids

_SHARED: dict[str, np.ndarray] = {}


class DeadlineExceeded(Exception):
    """The chunks did not all finish before the deadline; their workers were killed."""


def shared(name: str) -> np.ndarray:
    """Return an array published by the current :func:`ordered_map` call."""
    return _SHARED[name]


def _load_shared(paths: dict[str, str]) -> None:
    """Worker initializer: memory-map every published array."""
    _SHARED.clear()
    for name, path in paths.items():
        _SHARED[name] = np.load(path, mmap_mode="r")


def ordered_map(
    fn: Callable[..., Any],
    tasks: Sequence[tuple],
    n_jobs: int,
    *,
    arrays: dict[str, np.ndarray] | None = None,
    deadline: float | None = None,
) -> list[Any]:
    """
    Apply ``fn(*task)`` to every task and return the results in task order.

    Parameters
    ----------
    fn
        A module-level function (it is pickled by reference).
    tasks
        Argument tuples, one per chunk.
    n_jobs
        Processes to use. One (or a single task) runs serially in this process.
    arrays
        Numeric arrays the tasks read through :func:`shared` (no object dtype).
    deadline
        A ``time.monotonic()`` value. When it passes, the remaining chunks are
        cancelled, the workers are killed and :class:`DeadlineExceeded` is raised.

    Returns
    -------
    ``[fn(*task) for task in tasks]``, computed identically.

    Raises
    ------
    DeadlineExceeded
        If the deadline passed before every chunk finished.
    """
    arrays = arrays or {}
    n_jobs = max(1, min(int(n_jobs), len(tasks)))

    if n_jobs == 1:
        saved = dict(_SHARED)
        _SHARED.clear()
        _SHARED.update(arrays)
        try:
            results = []
            for task in tasks:
                if deadline is not None and time.monotonic() > deadline:
                    raise DeadlineExceeded()
                results.append(fn(*task))
            return results
        finally:
            _SHARED.clear()
            _SHARED.update(saved)

    from joblib.externals.loky import get_reusable_executor

    with tempfile.TemporaryDirectory(prefix="combobatch-shared-") as tmp_dir:
        paths = {}
        for name, array in arrays.items():
            path = os.path.join(tmp_dir, f"{name}.npy")
            np.save(path, np.ascontiguousarray(array))
            paths[name] = path
        executor = get_reusable_executor(
            max_workers=n_jobs,
            initializer=_load_shared,
            initargs=(paths,),
            reuse=False,
        )
        futures = [executor.submit(fn, *task) for task in tasks]
        worker_pids = _pool_pids(executor)
        try:
            results = []
            for future in futures:
                timeout = (
                    None if deadline is None else max(0.0, deadline - time.monotonic())
                )
                results.append(future.result(timeout=timeout))
            return results
        except FutureTimeout:
            for future in futures:
                future.cancel()
            # loky's kill_workers left the D1 pool alive after a timeout on a
            # 20,000-sample run (plan h230 261215): kill the workers by PID first. The
            # pool is read again because loky can replace a worker during the run.
            kill_pids(worker_pids | _pool_pids(executor))
            raise DeadlineExceeded() from None
        finally:
            # The workers map files in tmp_dir; they must be gone before it is removed.
            executor.shutdown(wait=True, kill_workers=True)
            kill_pids(worker_pids | _pool_pids(executor))


def _pool_pids(executor: Any) -> set[int]:
    """PIDs of a loky executor's worker processes (its private ``_processes`` dict)."""
    return set(getattr(executor, "_processes", None) or {})


def chunks(n_items: int, n_jobs: int, per_job: int = 4) -> list[tuple[int, int]]:
    """
    Split ``range(n_items)`` into contiguous ``(start, stop)`` chunks.

    About ``per_job`` chunks per process, so a slow chunk does not hold the others up.

    Returns
    -------
    The chunks in order; empty for ``n_items == 0``.
    """
    if n_items <= 0:
        return []
    n_chunks = max(1, min(n_items, max(1, n_jobs) * per_job))
    size = -(-n_items // n_chunks)
    return [(start, min(n_items, start + size)) for start in range(0, n_items, size)]
