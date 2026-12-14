"""Plan 261214: matrices reach R as one R matrix, never as a samples-wide data.frame.

The pandas2ri data.frame route protects one R object per column and aborts R above
~25,000 columns ("protect(): protection stack overflow"). ``matrix_to_r`` must hand R
the very same numbers the old route did, for any width. The R parts are skipped where
rpy2 / R are not installed (they run in the image).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from combobatch.methods.r_methods import _balanced_groups
from combobatch.methods.rinterop import r_available

needs_r = pytest.mark.skipif(not r_available(), reason="needs rpy2 and R")


class TestBalancedGroups:
    def test_every_block_once_in_order_within_group(self):
        sizes = [5, 300, 20, 20, 7, 150, 1]
        groups = _balanced_groups(sizes, 3)
        flat = sorted(position for group in groups for position in group)
        assert flat == list(range(len(sizes)))
        assert all(group == sorted(group) for group in groups)

    def test_totals_are_balanced(self):
        sizes = [100, 90, 80, 70, 60, 50, 40, 30, 20, 10]
        totals = [sum(sizes[i] for i in group) for group in _balanced_groups(sizes, 4)]
        assert max(totals) - min(totals) <= max(sizes)

    def test_more_groups_than_blocks(self):
        assert _balanced_groups([3, 1], 8) == [[0], [1]]


@needs_r
class TestMatrixToR:
    def _old_route(self, frame: pd.DataFrame):
        from rpy2.robjects.packages import importr

        from combobatch.methods.rinterop import py2rpy

        return importr("base").as_matrix(py2rpy(frame))

    def test_wide_float_matrix_converts(self):
        from combobatch.methods.rinterop import as_numpy, matrix_to_r

        values = np.random.default_rng(0).random((3, 60_000))
        back = as_numpy(matrix_to_r(values))
        assert np.array_equal(back, values)

    def test_same_numbers_and_type_as_the_data_frame_route(self):
        import rpy2.robjects as ro

        from combobatch.methods.rinterop import matrix_to_r

        rng = np.random.default_rng(1)
        frame = pd.DataFrame(
            rng.random((40, 7)).astype(np.float32),
            index=[f"g{i}" for i in range(40)],
            columns=[f"s{i}" for i in range(7)],
        )
        new = matrix_to_r(frame.to_numpy(), frame.index, frame.columns)
        old = self._old_route(frame)
        assert ro.r["identical"](ro.r["as.vector"](new), ro.r["as.vector"](old))[0]
        assert ro.r["typeof"](new)[0] == ro.r["typeof"](old)[0] == "double"
        assert list(ro.r["dim"](new)) == list(ro.r["dim"](old))

    def test_integer_counts_stay_integer(self):
        import rpy2.robjects as ro

        from combobatch.methods.rinterop import matrix_to_r

        counts = np.random.default_rng(2).integers(0, 50, (30, 6))
        frame = pd.DataFrame(counts)
        new = matrix_to_r(counts)
        old = self._old_route(frame)
        assert ro.r["typeof"](new)[0] == ro.r["typeof"](old)[0]
        assert ro.r["identical"](ro.r["as.vector"](new), ro.r["as.vector"](old))[0]
