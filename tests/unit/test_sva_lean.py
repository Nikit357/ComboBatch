"""``40_sva_lean`` computes what ``sva`` computes, without a samples x samples matrix.

Plan h230 261216: ``sva::num.sv`` / ``sva::sva`` build about 13 dense n x n matrices;
at 55,324 samples one job needed ~330 GB and killed the pod. ``40_sva_lean`` replaces
every n x n product with the same algebra through the design matrix or the genes x genes
Gram matrix. Plan h230 261217: ``04_sva`` stays the published SVA, byte for byte as in
0.1.3; ``40_sva_lean`` also handles constant genes and the case where the IRW weights
vanish (every gene tracks biology). These checks pin both: same number of surrogate
variables, same RNG draws, corrected matrices equal to ``04_sva`` to rounding where SVA
is well defined, and defined behaviour where it is not.

The R checks skip without R and sva; inside the image they all run.
"""

from __future__ import annotations

import hashlib
import inspect
import logging

import numpy as np
import pandas as pd
import pytest

from combobatch.methods import METHOD_REGISTRY
from combobatch.methods import r_methods
from combobatch.methods.base import MethodNoOpError
from combobatch.methods.rinterop import r_package_available, raise_if_out_of_memory

needs_sva = pytest.mark.skipif(
    not (r_package_available("sva") and r_package_available("limma")),
    reason="needs R with sva and limma",
)

# sha256 of inspect.getsource(normalize_sva) in ComboBatch 0.1.3 (plan 261217: 04_sva
# must stay the published SVA; any edit to it fails this test on purpose).
SVA_0_1_3_SOURCE_SHA256 = (
    "f03a7b99afe5404b8410ed6c0769f5be17b0564a94f1a1f19fb0fb0dc6c47419"
)


def latent_factor_data(n_samples: int, n_genes: int, seed: int = 7):
    """
    Expression with three biology groups and two hidden factors, as SVA expects them.

    Biology moves 10 % of the genes and the hidden factors 30 %: ``num.sv`` finds at
    least one surrogate variable and the IRW keeps weighted genes, so the full path
    (num.sv, irwsva, removeBatchEffect) runs without degenerating.
    """
    rng = np.random.default_rng(seed)
    bio = np.array(["A", "B", "C"])[rng.integers(0, 3, n_samples)]
    hidden = rng.normal(size=(n_samples, 2))
    loadings = rng.normal(scale=1.5, size=(2, n_genes))
    loadings[:, rng.random(n_genes) > 0.3] = 0.0
    bio_effect = rng.normal(scale=1.5, size=n_genes)
    bio_effect[rng.random(n_genes) > 0.1] = 0.0
    bio_shift = {"A": 0.0, "B": 1.0, "C": -1.0}
    values = (
        8.0
        + np.array([bio_shift[b] for b in bio])[:, None] * bio_effect
        + hidden @ loadings
        + rng.normal(scale=0.5, size=(n_samples, n_genes))
    )
    samples = [f"S{i:04d}" for i in range(n_samples)]
    genes = [f"G{j:04d}" for j in range(n_genes)]
    exp = pd.DataFrame(values, index=samples, columns=genes)
    ann = pd.DataFrame({"bio": bio, "batch": "b1"}, index=samples)
    return exp, ann


def biology_everywhere_data(n_samples: int = 300, n_genes: int = 200, seed: int = 11):
    """
    Every gene tracks biology strongly, as in h230's 4,688+-sample strategies.

    All biology p-values are ~0, so every IRW weight is 0 (plan 261217 §1.3).
    """
    rng = np.random.default_rng(seed)
    bio = np.array(["A", "B", "C"])[rng.integers(0, 3, n_samples)]
    hidden = rng.normal(size=(n_samples, 2))
    loadings = rng.normal(scale=1.5, size=(2, n_genes))
    bio_effect = rng.normal(loc=4.0, scale=1.0, size=n_genes)
    bio_shift = {"A": 0.0, "B": 1.0, "C": -1.0}
    values = (
        8.0
        + np.array([bio_shift[b] for b in bio])[:, None] * bio_effect
        + hidden @ loadings
        + rng.normal(scale=0.5, size=(n_samples, n_genes))
    )
    samples = [f"S{i:04d}" for i in range(n_samples)]
    genes = [f"G{j:04d}" for j in range(n_genes)]
    exp = pd.DataFrame(values, index=samples, columns=genes)
    ann = pd.DataFrame({"bio": bio, "batch": "b1"}, index=samples)
    return exp, ann


def seeded_original_sva(exp, ann, seed: int = 42) -> pd.DataFrame:
    """``04_sva`` after ``set.seed(seed)`` in R (04_sva itself never seeds R)."""
    import rpy2.robjects as ro

    ro.r["set.seed"](seed)
    return r_methods.normalize_sva(exp, ann, bio_col="bio")


class TestRegistry:
    def test_original_sva_has_no_hyperparameters(self):
        assert METHOD_REGISTRY["04_sva"].hyperparams == {}

    def test_lean_defaults(self):
        defaults = METHOD_REGISTRY["40_sva_lean"].defaults()
        assert defaults == {"seed": 42, "on_degenerate": "residual"}

    def test_defaults_never_reach_the_output_key(self):
        spec = METHOD_REGISTRY["40_sva_lean"]
        assert spec.non_default({"seed": 42, "on_degenerate": "residual"}) == {}

    def test_unknown_on_degenerate_is_rejected(self):
        with pytest.raises(ValueError, match="on_degenerate"):
            METHOD_REGISTRY["40_sva_lean"].validate_params({"on_degenerate": "skip"})

    def test_original_sva_source_is_the_0_1_3_source(self):
        source = inspect.getsource(r_methods.normalize_sva)
        assert hashlib.sha256(source.encode()).hexdigest() == SVA_0_1_3_SOURCE_SHA256


class TestOutOfMemoryMapping:
    def test_r_allocation_failure_becomes_memory_error(self):
        exc = RuntimeError("Error: cannot allocate vector of size 24.5 Gb")
        with pytest.raises(MemoryError, match="40_sva_lean: num.sv"):
            raise_if_out_of_memory(exc, "40_sva_lean: num.sv")

    def test_other_r_errors_pass_through(self):
        raise_if_out_of_memory(RuntimeError("system is computationally singular"), "x")


@needs_sva
class TestLeanEqualsOriginal:
    @pytest.mark.parametrize("n_samples, n_genes", [(300, 200), (200, 300)])
    def test_same_corrected_matrix(self, n_samples, n_genes):
        exp, ann = latent_factor_data(n_samples, n_genes)
        lean = r_methods.normalize_sva_lean(exp, ann, bio_col="bio", seed=42)
        original = seeded_original_sva(exp, ann, seed=42)
        assert lean.index.equals(original.index)
        assert lean.columns.equals(original.columns)
        rel = np.abs(lean.to_numpy() - original.to_numpy()) / np.maximum(
            np.abs(original.to_numpy()), 1e-12
        )
        assert rel.max() < 1e-8

    def test_same_number_of_surrogate_variables(self):
        import rpy2.robjects as ro

        from combobatch.methods.rinterop import matrix_to_r

        exp, ann = latent_factor_data(250, 180)
        r_mat = matrix_to_r(exp.T.to_numpy(), exp.columns, exp.index)
        frame = ro.DataFrame({"r_bio": ro.StrVector(ann["bio"].tolist())})
        mod = ro.r["model.matrix"](ro.Formula("~r_bio"), data=frame)
        ro.r(r_methods._SVA_LEAN_R)
        ro.r["set.seed"](42)
        lean = int(ro.r["cb_num_sv"](r_mat, mod)[0])
        ro.r["set.seed"](42)
        original = int(ro.r("sva::num.sv")(r_mat, mod)[0])
        assert lean == original >= 1

    def test_hat_diagonal_matches_the_hat_matrix(self):
        import rpy2.robjects as ro

        ro.r(r_methods._SVA_LEAN_R)
        ok = ro.r("""
            local({
              set.seed(1)
              mod <- model.matrix(~ f, data.frame(f = factor(sample(1:4, 500, TRUE))))
              A <- cb_hat_factor(mod)
              H <- mod %*% solve(t(mod) %*% mod) %*% t(mod)
              # Block-wise BLAS products round differently from the full product;
              # num.sv only uses ceiling(sum(.)), which must agree exactly.
              isTRUE(all.equal(cb_hat_diag(A, mod, block = 64L), unname(diag(H)),
                               tolerance = 1e-12)) &&
                ceiling(sum(cb_hat_diag(A, mod))) == ceiling(sum(diag(H)))
            })
            """)
        assert bool(ok[0])

    def test_permutations_draw_the_same_values(self):
        # sva permutes rows of res with t(apply(res, 1, sample)); the lean code permutes
        # columns of t(res). Same vectors, same order -> identical permuted matrix.
        import rpy2.robjects as ro

        same = ro.r("""
            local({
              res <- matrix(rnorm(40 * 25), 40, 25)
              set.seed(3); legacy <- t(apply(res, 1, sample, replace = FALSE))
              set.seed(3)
              rest <- t(res); res0t <- matrix(0, ncol(res), nrow(res))
              for (g in seq_len(nrow(res))) res0t[, g] <- sample(rest[, g], replace = FALSE)
              identical(legacy, t(res0t))
            })
            """)
        assert bool(same[0])

    def test_seed_makes_the_result_reproducible(self):
        exp, ann = latent_factor_data(200, 150)
        first = r_methods.normalize_sva_lean(exp, ann, bio_col="bio", seed=42)
        second = r_methods.normalize_sva_lean(exp, ann, bio_col="bio", seed=42)
        pd.testing.assert_frame_equal(first, second, check_exact=True)


@needs_sva
class TestCasesSvaDoesNotHandle:
    def test_degenerate_weights_fall_back_to_the_residual_vectors(self, caplog):
        exp, ann = biology_everywhere_data()
        with caplog.at_level(logging.WARNING, logger="combobatch"):
            out = r_methods.normalize_sva_lean(exp, ann, bio_col="bio", seed=42)
        assert "IRW weights vanished" in caplog.text
        assert np.isfinite(out.to_numpy()).all()
        assert not np.allclose(out.to_numpy(), exp.to_numpy())

    def test_degenerate_weights_fail_on_request(self):
        exp, ann = biology_everywhere_data()
        with pytest.raises(MethodNoOpError, match="IRW weights vanished"):
            r_methods.normalize_sva_lean(
                exp, ann, bio_col="bio", seed=42, on_degenerate="fail"
            )

    def test_constant_genes_pass_through_unchanged(self):
        exp, ann = latent_factor_data(300, 200)
        exp["CONST0"] = 0.0
        exp["CONST5"] = 5.0
        out = r_methods.normalize_sva_lean(exp, ann, bio_col="bio", seed=42)
        assert np.isfinite(out.to_numpy()).all()
        np.testing.assert_allclose(out["CONST0"], 0.0, atol=1e-10)
        np.testing.assert_allclose(out["CONST5"], 5.0, atol=1e-10)

    def test_constant_genes_do_not_change_the_other_genes(self):
        exp, ann = latent_factor_data(300, 200)
        without = r_methods.normalize_sva_lean(exp, ann, bio_col="bio", seed=42)
        with_const = exp.assign(CONST0=0.0)
        out = r_methods.normalize_sva_lean(with_const, ann, bio_col="bio", seed=42)
        np.testing.assert_allclose(
            out[exp.columns].to_numpy(), without.to_numpy(), rtol=1e-10, atol=1e-10
        )

    def test_rank_guard_instead_of_division_by_zero(self):
        import rpy2.robjects as ro
        from rpy2.rinterface_lib.embedded import RRuntimeError

        ro.r(r_methods._SVA_LEAN_R)
        # 5 genes x 50 samples of rank 2: the genes x genes route has no 3rd vector.
        with pytest.raises(RRuntimeError, match="rank below n.sv"):
            ro.r("""
                local({
                  set.seed(5)
                  x <- matrix(rnorm(5 * 2), 5, 2) %*% matrix(rnorm(2 * 50), 2, 50)
                  cb_top_vectors(x, 3)
                })
                """)
