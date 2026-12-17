"""Every method in the registry, against the shared output contract.

Parametrized over the whole registry. A method whose backend is missing is **skipped via
its declared capability flags**, never quietly passed — so on a bare laptop this
exercises the dependency-free methods and honestly reports the rest, while inside the
Docker image `tests/integration/test_methods_all_backends.py` asserts that nothing skips.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from combobatch.methods import METHOD_REGISTRY, resolve_reference_batch
from combobatch.methods.base import MethodNoOpError
from tests.conftest import make_expression

ALL_KEYS = sorted(METHOD_REGISTRY)


def run_method(key: str, exp, ann, **params):
    """Invoke a method the way the harmonizer will, skipping if its backend is absent."""
    spec = METHOD_REGISTRY[key]
    missing = spec.missing_backends()
    if missing:
        pytest.skip(f"{key} needs {', '.join(missing)}")

    call: dict[str, object] = {"batch_col": "batch", "bio_col": "bio"}
    if spec.uses_reference_batch:
        call["target_group"] = resolve_reference_batch(ann, "batch")
    call.update(params)
    try:
        return spec.fn(exp, ann, **call)
    except MethodNoOpError as exc:
        # Since 0.1.2 a method that cannot correct the data raises instead of returning
        # its input (plan 261214 Q4): on this toy data 04_sva / 40_sva_lean find no
        # surrogate variable and 09_ruv no control gene. The output contract does not
        # apply to such a call; TestNoOpMethods below pins that these raise.
        pytest.skip(f"{key} could not correct the toy data: {exc}")


class TestNoOpMethods:
    """A method that would return its input raises MethodNoOpError (plan 261214 Q4)."""

    @pytest.mark.parametrize(
        "key, reason",
        [
            ("04_sva", "num.sv found 0"),
            ("40_sva_lean", "num.sv found 0"),
            ("09_ruv", "fewer than 3 control genes"),
        ],
    )
    def test_raises_on_data_it_cannot_correct(self, key, reason, synthetic):
        spec = METHOD_REGISTRY[key]
        if spec.missing_backends():
            pytest.skip(f"{key} needs {', '.join(spec.missing_backends())}")
        exp, ann = synthetic
        with pytest.raises(MethodNoOpError, match=reason):
            spec.fn(exp, ann, batch_col="batch", bio_col="bio")


class TestOutputContract:
    @pytest.mark.parametrize("key", ALL_KEYS)
    def test_returns_a_dataframe(self, key, synthetic):
        exp, ann = synthetic
        assert isinstance(run_method(key, exp, ann), pd.DataFrame)

    @pytest.mark.parametrize("key", ALL_KEYS)
    def test_preserves_the_sample_index_and_its_order(self, key, synthetic):
        exp, ann = synthetic
        out = run_method(key, exp, ann)
        assert list(out.index) == list(exp.index)

    @pytest.mark.parametrize("key", ALL_KEYS)
    def test_output_is_not_entirely_missing(self, key, synthetic):
        exp, ann = synthetic
        out = run_method(key, exp, ann)
        assert out.notna().any().any(), f"{key} returned an all-NaN matrix"

    @pytest.mark.parametrize("key", ALL_KEYS)
    def test_gene_space_is_preserved_or_documented(self, key, synthetic):
        exp, ann = synthetic
        out = run_method(key, exp, ann)
        if key == "25_angel":
            # The one method that reduces the gene space by design.
            assert out.shape[1] <= exp.shape[1]
        else:
            assert list(out.columns) == list(exp.columns)

    @pytest.mark.parametrize("key", ALL_KEYS)
    def test_is_deterministic(self, key, synthetic):
        exp, ann = synthetic
        first = run_method(key, exp, ann)
        second = run_method(key, exp, ann)
        pd.testing.assert_frame_equal(first, second)

    @pytest.mark.parametrize("key", ALL_KEYS)
    def test_does_not_mutate_its_input(self, key, synthetic):
        exp, ann = synthetic
        before = exp.copy()
        run_method(key, exp, ann)
        pd.testing.assert_frame_equal(exp, before)


class TestBaselineBehaviour:
    def test_raw_is_an_exact_passthrough(self, synthetic):
        exp, ann = synthetic
        pd.testing.assert_frame_equal(run_method("01_raw", exp, ann), exp)

    def test_raw_returns_a_copy_not_the_same_object(self, synthetic):
        exp, ann = synthetic
        assert run_method("01_raw", exp, ann) is not exp

    def test_median_scaling_aligns_batch_medians(self, synthetic_with_batch_effect):
        exp, ann = synthetic_with_batch_effect
        out = run_method("02_median_scaling", exp, ann)
        medians = out.groupby(ann["batch"]).median().mean(axis=1)
        assert medians.max() - medians.min() < 0.5

    def test_rank_output_is_bounded(self, synthetic):
        exp, ann = synthetic
        out = run_method("18_rank", exp, ann)
        assert out.min().min() > 0.0
        assert out.max().max() < 1.0

    def test_quantile_gives_every_sample_the_same_distribution(self, synthetic):
        exp, ann = synthetic
        out = run_method("17_quantile", exp, ann)
        sorted_rows = out.apply(lambda row: row.sort_values().values, axis=1)
        first = sorted_rows.iloc[0]
        assert all((row == first).all() for row in sorted_rows)


class TestRnaseqOnlyGuard:
    @pytest.mark.parametrize("key", ["22_tmm", "23_vst"])
    def test_microarray_labels_raise_not_implemented(self, key):
        exp, ann = make_expression()
        ann = ann.copy()
        ann.loc[ann.index[:5], "batch"] = "GPL570_FFPE"
        spec = METHOD_REGISTRY[key]
        # The guard runs before any backend check, so this holds with or without R.
        with pytest.raises(NotImplementedError, match="RNA-seq only"):
            spec.fn(exp, ann, batch_col="batch", bio_col="bio")

    def test_guard_names_an_offending_label(self):
        exp, ann = make_expression()
        ann = ann.copy()
        ann.loc[ann.index[:5], "batch"] = "GPL570_FFPE"
        with pytest.raises(NotImplementedError, match="GPL570_FFPE"):
            METHOD_REGISTRY["22_tmm"].fn(exp, ann, batch_col="batch", bio_col="bio")


class TestResolveReferenceBatch:
    def test_picks_the_largest_batch_by_default(self):
        _, ann = make_expression(n_samples=30, n_batches=3)
        ann = ann.copy()
        ann["batch"] = ["Big"] * 20 + ["Small"] * 10
        assert resolve_reference_batch(ann, "batch") == "Big"

    def test_honours_an_explicit_request(self):
        _, ann = make_expression()
        assert resolve_reference_batch(ann, "batch", "Batch1") == "Batch1"

    def test_unknown_request_raises(self):
        _, ann = make_expression()
        with pytest.raises(ValueError, match="not a value of"):
            resolve_reference_batch(ann, "batch", "NoSuchBatch")


class TestDefaultsThatWouldReturnNothing:
    """Two methods shipped defaults that produce an empty or NaN result in silence."""

    def test_harmonizr_does_not_default_to_a_mode_that_returns_nothing(self):
        """HarmonizR's own default, mode 1, writes a three-byte file and exits 0.

        Modes 1 and 3 are the `mean.only = FALSE` pair; both return nothing on a matrix
        without missing values, measured on exponential and normal data.
        """
        spec = METHOD_REGISTRY["21_harmonizr"]
        mode = spec.hyperparams["combat_mode"]
        assert mode.default in (2, 4), (
            f"combat_mode defaults to {mode.default}, which returns an empty matrix; "
            f"only modes 2 and 4 produce output"
        )
        assert set(mode.choices) == {1, 2, 3, 4}

    def test_shambhala_refuses_a_nan_result(self):
        """It degrades to NaN on a narrow matrix rather than failing.

        At 80 samples: 200 genes gives 100% NaN, 400 gives 15%, 800 gives none. The
        partial case is the dangerous one — nothing downstream would notice.
        """
        from combobatch.methods import shambhala_method

        assert shambhala_method._MAX_NAN_FRACTION <= 0.01
        source = Path(shambhala_method.__file__).read_text()
        assert "nan_fraction" in source and "raise RuntimeError" in source

    def test_the_selftest_reports_rpy2_from_distribution_metadata(self):
        """`rpy2.__version__` is undefined in 3.6, and reported a working install as absent."""
        from combobatch.cli import selftest_cmd

        # Comments naming the trap must not count as falling into it.
        source = Path(selftest_cmd.__file__).read_text()
        code = "\n".join(
            line for line in source.splitlines() if not line.lstrip().startswith("#")
        )
        assert "rpy2.__version__" not in code
        assert "importlib.metadata" in code
