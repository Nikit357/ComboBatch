"""The lean SVA engine computes what ``sva`` computes, without a samples x samples matrix.

Plan h230 261216: legacy ``sva::num.sv`` / ``sva::sva`` build about 13 dense n x n
matrices; at 55,324 samples one job needed ~330 GB and killed the pod. The lean engine
replaces every n x n product with the same algebra through the design matrix or the
genes x genes Gram matrix. These checks pin that it is the *same* computation: same
number of surrogate variables, same RNG draws, corrected matrices equal to rounding.

The R checks skip without R and sva; inside the image they all run.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from combobatch.methods import METHOD_REGISTRY
from combobatch.methods import r_methods
from combobatch.methods.rinterop import r_package_available, raise_if_out_of_memory

needs_sva = pytest.mark.skipif(
    not (r_package_available("sva") and r_package_available("limma")),
    reason="needs R with sva and limma",
)


def latent_factor_data(n_samples: int, n_genes: int, seed: int = 7):
    """
    Expression with three biology groups and two hidden factors, as SVA expects them.

    Biology moves 10 % of the genes and the hidden factors 30 %: ``num.sv`` finds at
    least one surrogate variable, so the full path (num.sv, irwsva,
    removeBatchEffect) runs. SVA's weights assume most genes are unrelated to
    biology; when every gene is (an earlier version of this fixture), the gene
    weights of irwsva's second iteration are all 0 and the weighted matrix is zero:
    legacy then continues with arbitrary eigenvectors of a zero matrix, the lean
    engine fails the job (NaN vectors -> MethodNoOpError).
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


class TestRegistry:
    def test_lean_engine_and_seed_are_the_defaults(self):
        defaults = METHOD_REGISTRY["04_sva"].defaults()
        assert defaults == {"engine": "lean", "seed": 42}

    def test_defaults_never_reach_the_output_key(self):
        # combined_param_tag encodes non-default values only: existing S3 keys of
        # 04_sva stay valid after 0.1.4.
        spec = METHOD_REGISTRY["04_sva"]
        assert spec.non_default({"engine": "lean", "seed": 42}) == {}

    def test_unknown_engine_is_rejected(self):
        with pytest.raises(ValueError, match="engine"):
            METHOD_REGISTRY["04_sva"].validate_params({"engine": "fast"})


class TestOutOfMemoryMapping:
    def test_r_allocation_failure_becomes_memory_error(self):
        exc = RuntimeError("Error: cannot allocate vector of size 24.5 Gb")
        with pytest.raises(MemoryError, match="04_sva: num.sv"):
            raise_if_out_of_memory(exc, "04_sva: num.sv")

    def test_other_r_errors_pass_through(self):
        raise_if_out_of_memory(RuntimeError("system is computationally singular"), "x")


@needs_sva
class TestLeanEqualsLegacy:
    @pytest.mark.parametrize("n_samples, n_genes", [(300, 200), (200, 300)])
    def test_same_corrected_matrix(self, n_samples, n_genes):
        exp, ann = latent_factor_data(n_samples, n_genes)
        lean = r_methods.normalize_sva(exp, ann, bio_col="bio", engine="lean", seed=42)
        legacy = r_methods.normalize_sva(
            exp, ann, bio_col="bio", engine="legacy", seed=42
        )
        assert lean.index.equals(legacy.index) and lean.columns.equals(legacy.columns)
        rel = np.abs(lean.to_numpy() - legacy.to_numpy()) / np.maximum(
            np.abs(legacy.to_numpy()), 1e-12
        )
        assert rel.max() < 1e-9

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
        legacy = int(ro.r("sva::num.sv")(r_mat, mod)[0])
        assert lean == legacy >= 1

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
        first = r_methods.normalize_sva(exp, ann, bio_col="bio", seed=42)
        second = r_methods.normalize_sva(exp, ann, bio_col="bio", seed=42)
        pd.testing.assert_frame_equal(first, second, check_exact=True)
