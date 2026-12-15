"""Plan 261214: the process-parallel metric loops give the serial values, exactly.

Groups A, B and D split their loops over ``OMP_NUM_THREADS`` loky processes. Every
value must be bit-identical (``==``) to the serial run, so metric tables of jobs run on
0.1.1 and on 0.1.2 stay comparable. D1 now has a time budget per column.
"""

from __future__ import annotations

import math
import time

import numpy as np
import pandas as pd
import pytest

from combobatch.metrics import groups
from combobatch.metrics.parallel import DeadlineExceeded, chunks, ordered_map


def _toy(n: int = 400, n_genes: int = 20):
    rng = np.random.default_rng(1)
    ann = pd.DataFrame(
        {
            "B": rng.choice([f"b{i}" for i in range(6)], n),
            "C": rng.choice([f"c{i}" for i in range(9)], n),
            "Y": rng.choice(["x", "y", "z"], n),
        }
    )
    ann.loc[rng.choice(n, 15, replace=False), "C"] = np.nan
    exp = pd.DataFrame(
        rng.normal(size=(n, n_genes)).astype(np.float32),
        columns=[f"G{i}" for i in range(n_genes)],
    )
    exp.iloc[rng.choice(n, 20), 2] = np.nan
    pca = rng.normal(size=(n, 12))
    eigenvalues = np.sort(rng.random(12))[::-1]
    columns = groups.MetricColumns("B", "Y", "C", ("B", "C"), ("Y",), "Y")
    return exp, ann, pca, eigenvalues, columns


def _assert_identical(first: dict, second: dict) -> None:
    assert list(first) == list(second)
    for key in first:
        a, b = first[key], second[key]
        both_nan = isinstance(a, float) and math.isnan(a) and math.isnan(b)
        assert both_nan or a == b, key


@pytest.fixture
def parallel(monkeypatch):
    """Run the parallel path even on toy data."""
    monkeypatch.setattr(groups, "PARALLEL_MIN_SAMPLES", 0)

    def run(threads: str, fn, *args, **kwargs):
        monkeypatch.setenv("OMP_NUM_THREADS", threads)
        return fn(*args, **kwargs)

    return run


@pytest.mark.filterwarnings("ignore")
class TestSerialEqualsParallel:
    def test_group_a(self, parallel):
        _, ann, pca, eig, columns = _toy()
        args = (groups.compute_group_a, pca, eig, ann, columns)
        serial = parallel("1", *args, n_dsc_permutations=99)
        assert serial["dsc_pvalue_B"] > 0
        _assert_identical(serial, parallel("3", *args, n_dsc_permutations=99))

    def test_group_b(self, parallel):
        _, ann, pca, _, columns = _toy()
        args = (groups.compute_group_b, pca, ann, columns)
        _assert_identical(parallel("1", *args), parallel("3", *args))

    def test_group_d(self, parallel):
        exp, ann, _, _, columns = _toy()
        args = (groups.compute_group_d, exp, ann, columns)
        serial = parallel("1", *args)
        assert not math.isnan(serial["ks_mean_D_B"])
        _assert_identical(serial, parallel("3", *args))


class TestD1PerColumnBudget:
    def test_a_slow_column_does_not_wipe_the_others(self, monkeypatch):
        exp, ann, _, _, columns = _toy()
        real = groups._ks_pairwise

        def slow_for_c(aligned, labels, **kwargs):
            if set(labels) == set(ann["C"].dropna()):
                raise DeadlineExceeded()
            return real(aligned, labels, **kwargs)

        monkeypatch.setattr(groups, "_ks_pairwise", slow_for_c)
        result = groups.compute_group_d(exp, ann, columns)

        assert not math.isnan(result["ks_mean_D_B"])
        assert math.isnan(result["ks_mean_D_C"])
        assert result["error_D1_C"] == "timeout"
        assert result["error_D1"] == "C: timeout"
        assert "error_D1_B" not in result


def _sleep_then(seconds: float, value: int) -> int:
    time.sleep(seconds)
    return value


def _record_pid_then_sleep(folder: str, value: int) -> int:
    import os

    with open(os.path.join(folder, f"{os.getpid()}.pid"), "w") as handle:
        handle.write(str(os.getpid()))
    time.sleep(60)
    return value


class TestOrderedMap:
    def test_order_is_kept(self):
        tasks = [(0.2 if i == 0 else 0.0, i) for i in range(6)]
        assert ordered_map(_sleep_then, tasks, 3) == list(range(6))

    def test_deadline_stops_the_workers(self):
        started = time.monotonic()
        with pytest.raises(DeadlineExceeded):
            ordered_map(_sleep_then, [(30.0, 1), (30.0, 2)], 2, deadline=started + 2.0)
        assert time.monotonic() - started < 20

    def test_deadline_kills_every_pool_worker(self, tmp_path):
        import psutil

        started = time.monotonic()
        tasks = [(str(tmp_path), i) for i in range(4)]
        with pytest.raises(DeadlineExceeded):
            ordered_map(_record_pid_then_sleep, tasks, 4, deadline=started + 3.0)
        pids = [int(path.read_text()) for path in tmp_path.glob("*.pid")]
        assert pids
        time.sleep(0.5)
        for pid in pids:
            assert not psutil.pid_exists(pid) or (
                psutil.Process(pid).status() == psutil.STATUS_ZOMBIE
            )

    def test_serial_deadline(self):
        with pytest.raises(DeadlineExceeded):
            ordered_map(_sleep_then, [(0.0, 1)], 1, deadline=time.monotonic() - 1)

    def test_chunks_cover_the_range_in_order(self):
        parts = chunks(103, 4)
        assert parts[0][0] == 0 and parts[-1][1] == 103
        assert all(a[1] == b[0] for a, b in zip(parts, parts[1:]))
        assert chunks(0, 4) == []
