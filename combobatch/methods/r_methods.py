"""The 21 harmonization methods that run through R.

Two calling conventions, both ported from the donor benchmark:

* **In-memory** via ``importr`` — used where the R function takes a matrix directly.
* **File round-trip** — the matrix is written into a ``TemporaryDirectory``, an R script
  reads and writes files there, and Python reads the result back. Brittle-looking, but
  it isolates R's memory per call, which matters over thousands of jobs.

Systematic changes from the donor:

* Every argument that was frozen inside an interpolated R string (``polyFit(dis, 9)``,
  ``RUVIII(k=5)``, ``log_target=FALSE``, ...) is now a declared hyperparameter, threaded
  through :func:`combobatch.methods.rinterop.r_arglist`, which is the injection boundary.
* ``target_group`` is resolved by the caller, never defaulted to a dataset-specific name.
* ``37_fabatch`` is repaired: it called an API that does not exist and silently returned
  *uncorrected* data (see :func:`normalize_fabatch`).
"""

from __future__ import annotations

import os
import tempfile

import numpy as np
import pandas as pd

from combobatch.methods.base import (
    MethodNoOpError,
    assert_rnaseq_only,
    drop_na_genes,
)
from combobatch.logging_utils import get_logger, worker_threads
from combobatch.methods.python_methods import DEFAULT_CONTROL_GENES
from combobatch.methods.rinterop import (
    as_numpy,
    matrix_to_r,
    py2rpy,
    r_arglist,
    r_gc,
    r_literal,
    raise_if_out_of_memory,
    require_r_packages,
)


def _ro():
    """Return the rpy2 robjects module, imported lazily."""
    import rpy2.robjects as ro

    return ro


def _importr(name: str):
    """Import an R package through rpy2."""
    from rpy2.robjects.packages import importr

    return importr(name)


# Lean SVA of 40_sva_lean (plans h230 261216 / 261217): sva 3.58's num.sv("be") +
# irwsva.build + f.pvalue with every samples x samples matrix replaced by the same
# algebra through the design matrix (H = A t(mod), A = mod (mod'mod)^-1) or the
# genes x genes Gram matrix. sva builds several dense n x n matrices (24.5 GB each at
# 55,324 samples, ~330 GB per job) and killed the h230 pod; this code peaked at 58 GB on
# the same size. Same quantities, same RNG draws in the same order, same n.sv. 04_sva
# keeps calling sva itself (Daniil, plan 261217).
_SVA_LEAN_R = r"""
cb_hat_factor <- function(design) design %*% solve(t(design) %*% design)
cb_resid <- function(x, design, A = cb_hat_factor(design), block = 4096L) {
  xa <- x %*% A
  out <- x
  for (s in seq(1L, ncol(x), by = block)) {
    j <- s:min(ncol(x), s + block - 1L)
    out[, j] <- x[, j] - xa %*% t(design[j, , drop = FALSE])
  }
  out
}
cb_hat_diag <- function(A, design, block = 4096L) {
  d <- numeric(nrow(design))
  for (s in seq(1L, nrow(design), by = block)) {
    i <- s:min(nrow(design), s + block - 1L)
    hb <- A[i, , drop = FALSE] %*% t(design)
    d[i] <- hb[cbind(seq_along(i), i)]
  }
  d
}
cb_sq_singular <- function(x) {
  g <- if (ncol(x) <= nrow(x)) crossprod(x) else tcrossprod(x)
  eigen(g, symmetric = TRUE, only.values = TRUE)$values
}
cb_num_sv <- function(dat, mod, B = 20, sv.sig = 0.10) {
  n <- ncol(dat); m <- nrow(dat)
  A <- cb_hat_factor(mod)
  res <- cb_resid(dat, mod, A)
  ndf <- min(m, n) - ceiling(sum(cb_hat_diag(A, mod)))
  d2 <- cb_sq_singular(res)
  dstat <- d2[1:ndf] / sum(d2[1:ndf])
  dstat0 <- matrix(0, nrow = B, ncol = ndf)
  # sva permutes each gene's residuals with t(apply(res, 1, sample)); a gene stored as
  # a column is contiguous, and the same vectors sampled in the same order give the
  # same RNG draws.
  rest <- t(res); rm(res)
  res0t <- matrix(0, n, m)
  for (i in 1:B) {
    for (g in seq_len(m)) res0t[, g] <- sample(rest[, g], replace = FALSE)
    res0 <- cb_resid(t(res0t), mod, A)
    d20 <- cb_sq_singular(res0)
    rm(res0)
    dstat0[i, ] <- d20[1:ndf] / sum(d20[1:ndf])
  }
  psv <- rep(1, n)
  for (i in 1:ndf) psv[i] <- mean(dstat0[, i] >= dstat[i])
  for (i in 2:ndf) psv[i] <- max(psv[(i - 1)], psv[i])
  as.numeric(sum(psv <= sv.sig))
}
cb_top_vectors <- function(x, k) {
  if (ncol(x) <= nrow(x)) {
    return(eigen(crossprod(x), symmetric = TRUE)$vectors[, 1:k, drop = FALSE])
  }
  e <- eigen(tcrossprod(x), symmetric = TRUE)
  # The genes x genes route divides by the singular values: below rank n.sv the
  # vectors are undefined (sva's own n x n route returns an arbitrary basis there).
  if (!(e$values[k] > max(dim(x)) * .Machine$double.eps * e$values[1])) {
    stop("cb_sva_lean: the matrix has rank below n.sv")
  }
  v <- crossprod(x, e$vectors[, 1:k, drop = FALSE])
  sweep(v, 2, sqrt(e$values[1:k]), "/")
}
cb_f_pvalue <- function(dat, mod, mod0) {
  n <- ncol(dat); df1 <- ncol(mod); df0 <- ncol(mod0)
  r1 <- cb_resid(dat, mod); rss1 <- rowSums(r1 * r1); rm(r1)
  r0 <- cb_resid(dat, mod0); rss0 <- rowSums(r0 * r0); rm(r0)
  fstats <- ((rss0 - rss1) / (df1 - df0)) / (rss1 / (n - df1))
  1 - pf(fstats, df1 = (df1 - df0), df2 = (n - df1))
}
cb_irwsva <- function(dat, mod, mod0, n.sv, B = 5, min_weight = 1e-8) {
  vectors <- cb_top_vectors(cb_resid(dat, mod), n.sv)
  n_weighted <- nrow(dat)
  for (i in 1:B) {
    ptmp <- cb_f_pvalue(dat, cbind(mod, vectors), cbind(mod0, vectors))
    pprob.b <- (1 - sva:::edge.lfdr(ptmp))
    ptmp <- cb_f_pvalue(dat, cbind(mod0, vectors), cbind(mod0))
    pprob.gam <- (1 - sva:::edge.lfdr(ptmp))
    pprob <- pprob.gam * (1 - pprob.b)
    n_weighted <- sum(pprob > min_weight)
    # The IRW needs >= n.sv weighted genes. With thousands of samples every gene tracks
    # biology, all weights are 0 and the "top vectors" of the zero matrix are arbitrary
    # (sva returns whatever svd() gives; plan h230 261217). Return the last defined
    # vectors and say so.
    if (n_weighted < n.sv) {
      return(list(sv = vectors, degenerate = TRUE, iteration = i,
                  n_weighted = n_weighted))
    }
    dats <- dat * pprob
    dats <- dats - rowMeans(dats)
    vectors <- cb_top_vectors(dats, n.sv)
  }
  list(sv = vectors, degenerate = FALSE, iteration = B, n_weighted = n_weighted)
}
"""

SVA_LEAN_ON_DEGENERATE = ("residual", "fail")


# ── In-memory methods ─────────────────────────────────────────────────────────────


def normalize_limma(
    exp_df: pd.DataFrame, ann_df: pd.DataFrame, *, batch_col: str, **kw
) -> pd.DataFrame:
    """
    ``limma::removeBatchEffect`` (Ritchie et al. 2015).

    Returns
    -------
    Batch-corrected expression matrix.
    """
    require_r_packages("03_limma", ("limma",))
    ro = _ro()
    limma, base = _importr("limma"), _importr("base")

    batches = ann_df.loc[exp_df.index, batch_col].astype(str).values
    r_mat = matrix_to_r(exp_df.T.to_numpy(), exp_df.columns, exp_df.index)
    result = as_numpy(limma.removeBatchEffect(r_mat, batch=ro.StrVector(batches)))
    out = pd.DataFrame(result.T, index=exp_df.index, columns=exp_df.columns)
    r_gc()
    return out


def normalize_sva(
    exp_df: pd.DataFrame, ann_df: pd.DataFrame, *, bio_col: str, **kw
) -> pd.DataFrame:
    """
    Surrogate Variable Analysis (Leek & Storey 2012), with biology protected in the model.

    Returns
    -------
    SVA-corrected expression matrix.

    Raises
    ------
    MethodNoOpError
        When ``num.sv`` finds no surrogate variable, or ``sva()`` /
        ``removeBatchEffect()`` fail in R: the job fails instead of writing its input
        back as a corrected matrix (Daniil, plan 261214 Q4).
    """
    require_r_packages("04_sva", ("sva", "limma"))
    from rpy2.rinterface_lib.embedded import RRuntimeError

    ro = _ro()
    sva, limma, base = _importr("sva"), _importr("limma"), _importr("base")

    bio = ann_df.loc[exp_df.index, bio_col].fillna("Unknown").astype(str).values
    frame = ro.DataFrame({"r_bio": ro.StrVector(bio)})
    formula = "~r_bio" if len(set(bio)) >= 2 else "~1"
    mod = ro.r["model.matrix"](ro.Formula(formula), data=frame)
    mod0 = ro.r["model.matrix"](ro.Formula("~1"), data=frame)

    exp_in, _ = drop_na_genes(exp_df)
    r_mat = matrix_to_r(exp_in.T.to_numpy(), exp_in.columns, exp_in.index)

    n_sv = sva.num_sv(r_mat, mod)
    if int(n_sv[0]) == 0:
        raise MethodNoOpError("04_sva: num.sv found 0 surrogate variables")

    try:
        sv_obj = sva.sva(r_mat, mod, mod0, n_sv=n_sv)
    except RRuntimeError as exc:
        raise MethodNoOpError(f"04_sva: sva() failed: {exc}") from exc

    surrogates = as_numpy(sv_obj.rx2("sv"))
    if surrogates.ndim == 1:
        surrogates = surrogates.reshape(-1, 1)
    elif surrogates.shape[0] != len(exp_in) and surrogates.shape[1] == len(exp_in):
        surrogates = surrogates.T

    try:
        result = limma.removeBatchEffect(
            r_mat,
            covariates=matrix_to_r(surrogates, exp_in.index, None),
        )
    except RRuntimeError as exc:
        raise MethodNoOpError(f"04_sva: removeBatchEffect() failed: {exc}") from exc

    out = pd.DataFrame(as_numpy(result).T, index=exp_in.index, columns=exp_in.columns)
    r_gc()
    return out


def normalize_sva_lean(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    bio_col: str,
    seed: int | None = 42,
    on_degenerate: str = "residual",
    **kw,
) -> pd.DataFrame:
    """
    SVA for large matrices: ``04_sva``'s algorithm without any samples x samples matrix.

    ``num.sv`` (method "be", 20 permutations) counts the surrogate variables, the
    iteratively re-weighted step (``irwsva.build``) estimates them, and
    ``limma::removeBatchEffect`` regresses them out, as in ``04_sva``. Every n x n
    product of ``sva`` is replaced by the same algebra: the hat matrix
    H = mod (mod'mod)^-1 mod' is applied through the design matrix in blocks of 4,096
    samples, singular values come from the genes x genes Gram matrix, and the top right
    singular vectors from its eigenvectors when there are more samples than genes
    (55,324 samples: 57.9 GB instead of ~330 GB). With the same seed and data on which
    ``sva`` is well defined, the corrected matrix equals ``04_sva``'s to rounding.

    Three cases where ``sva`` fails or returns an arbitrary result are handled
    (plan h230 261217):

    * genes constant over all samples (F test 0 / 0) are left out of the surrogate
      variable fit and returned unchanged;
    * when fewer than ``n.sv`` genes keep an IRW weight (every gene tracks biology,
      usual above a few thousand samples), the weighted matrix has rank < ``n.sv`` and
      its top vectors are arbitrary; ``on_degenerate`` decides what happens;
    * a weighted matrix of rank below ``n.sv`` in the genes x genes route fails the
      job instead of dividing by a zero singular value.

    Parameters
    ----------
    exp_df, ann_df
        Expression (samples x genes) and annotation.
    bio_col
        Biology column protected in the model.
    seed
        Seeds R's RNG before ``num.sv``'s permutations; ``None`` keeps R's state.
    on_degenerate
        ``"residual"``: stop the IRW and use the last defined vectors (at iteration 1
        the top ``n.sv`` principal components of the residuals after the biology fit),
        logged as a warning; ``"fail"``: raise ``MethodNoOpError``.

    Returns
    -------
    SVA-corrected expression matrix.

    Raises
    ------
    MethodNoOpError
        When ``num.sv`` finds no surrogate variable, the IRW degenerates with
        ``on_degenerate="fail"``, or R fails otherwise.
    MemoryError
        When R cannot allocate memory, so a scheduler can retry with a larger budget.
    """
    if on_degenerate not in SVA_LEAN_ON_DEGENERATE:
        raise ValueError(
            f"40_sva_lean: on_degenerate must be one of {SVA_LEAN_ON_DEGENERATE}, "
            f"got {on_degenerate!r}"
        )
    require_r_packages("40_sva_lean", ("sva", "limma"))
    from rpy2.rinterface_lib.embedded import RRuntimeError

    ro = _ro()
    limma = _importr("limma")
    log = get_logger()

    bio = ann_df.loc[exp_df.index, bio_col].fillna("Unknown").astype(str).values
    frame = ro.DataFrame({"r_bio": ro.StrVector(bio)})
    formula = "~r_bio" if len(set(bio)) >= 2 else "~1"
    mod = ro.r["model.matrix"](ro.Formula(formula), data=frame)
    mod0 = ro.r["model.matrix"](ro.Formula("~1"), data=frame)

    exp_in, _ = drop_na_genes(exp_df)
    varying = exp_in.columns[(exp_in.max() > exp_in.min()).to_numpy()]
    n_constant = exp_in.shape[1] - len(varying)
    if n_constant:
        log.info(
            "40_sva_lean: %d constant genes left out of the surrogate variable fit",
            n_constant,
        )
    fit_in = exp_in[varying]
    r_fit = matrix_to_r(fit_in.T.to_numpy(), fit_in.columns, fit_in.index)
    del fit_in

    ro.r(_SVA_LEAN_R)
    if seed is not None:
        ro.r["set.seed"](int(seed))
    try:
        n_sv = ro.r["cb_num_sv"](r_fit, mod)
    except RRuntimeError as exc:
        raise_if_out_of_memory(exc, "40_sva_lean: num.sv")
        raise MethodNoOpError(f"40_sva_lean: num.sv failed: {exc}") from exc
    if int(n_sv[0]) == 0:
        raise MethodNoOpError("40_sva_lean: num.sv found 0 surrogate variables")

    try:
        irw = ro.r["cb_irwsva"](r_fit, mod, mod0, n_sv)
    except RRuntimeError as exc:
        raise_if_out_of_memory(exc, "40_sva_lean: irwsva")
        raise MethodNoOpError(f"40_sva_lean: irwsva failed: {exc}") from exc
    del r_fit
    degenerate = bool(irw.rx2("degenerate")[0])
    iteration = int(irw.rx2("iteration")[0])
    n_weighted = int(irw.rx2("n_weighted")[0])
    log.info(
        "40_sva_lean: n.sv=%d, IRW iterations=%d, genes weighted=%d of %d, "
        "degenerate=%s",
        int(n_sv[0]),
        iteration,
        n_weighted,
        len(varying),
        degenerate,
    )
    if degenerate:
        message = (
            f"40_sva_lean: IRW weights vanished at iteration {iteration} "
            f"({n_weighted} of {len(varying)} genes weighted, n.sv={int(n_sv[0])})"
        )
        if on_degenerate == "fail":
            raise MethodNoOpError(message)
        log.warning(
            "%s: surrogate variables = the vectors of iteration %d "
            "(residual principal components at iteration 1)",
            message,
            iteration,
        )

    surrogates = as_numpy(irw.rx2("sv"))
    if surrogates.ndim == 1:
        surrogates = surrogates.reshape(-1, 1)

    r_mat = matrix_to_r(exp_in.T.to_numpy(), exp_in.columns, exp_in.index)
    try:
        result = limma.removeBatchEffect(
            r_mat,
            covariates=matrix_to_r(surrogates, exp_in.index, None),
        )
    except RRuntimeError as exc:
        raise_if_out_of_memory(exc, "40_sva_lean: removeBatchEffect")
        raise MethodNoOpError(
            f"40_sva_lean: removeBatchEffect() failed: {exc}"
        ) from exc

    out = pd.DataFrame(as_numpy(result).T, index=exp_in.index, columns=exp_in.columns)
    r_gc()
    return out


def normalize_combat(
    exp_df: pd.DataFrame, ann_df: pd.DataFrame, *, batch_col: str, bio_col: str, **kw
) -> pd.DataFrame:
    """
    ComBat empirical-Bayes correction (Johnson et al. 2007).

    Returns
    -------
    ComBat-corrected expression matrix.
    """
    require_r_packages("05_combat", ("sva",))
    ro = _ro()
    sva, base = _importr("sva"), _importr("base")

    batches = ann_df.loc[exp_df.index, batch_col].astype(str).values
    bio = ann_df.loc[exp_df.index, bio_col].fillna("Unknown").astype(str).values
    r_mat = matrix_to_r(exp_df.T.to_numpy(), exp_df.columns, exp_df.index)

    if len(set(bio)) >= 2:
        mod = ro.r["model.matrix"](
            ro.Formula("~r_bio"), data=ro.DataFrame({"r_bio": ro.StrVector(bio)})
        )
    else:
        mod = ro.rinterface.NULL

    result = sva.ComBat(dat=r_mat, batch=ro.StrVector(batches), mod=mod)
    out = pd.DataFrame(as_numpy(result).T, index=exp_df.index, columns=exp_df.columns)
    r_gc()
    return out


def normalize_combat_seq(
    exp_df: pd.DataFrame, ann_df: pd.DataFrame, *, batch_col: str, bio_col: str, **kw
) -> pd.DataFrame:
    """
    ComBat-seq (Zhang et al. 2020), on integer-rounded counts.

    Returns
    -------
    ComBat-seq-corrected expression matrix.
    """
    require_r_packages("06_combat_seq", ("sva",))
    ro = _ro()
    sva, base = _importr("sva"), _importr("base")

    batches = ann_df.loc[exp_df.index, batch_col].astype(str).values
    bio = ann_df.loc[exp_df.index, bio_col].fillna("Unknown").astype(str).values
    counts = np.round(exp_df.values).astype(int).clip(0)
    r_mat = matrix_to_r(counts.T, exp_df.columns, exp_df.index)
    group = ro.StrVector(bio) if len(set(bio)) >= 2 else ro.rinterface.NULL

    result = sva.ComBat_seq(counts=r_mat, batch=ro.StrVector(batches), group=group)
    out = pd.DataFrame(as_numpy(result).T, index=exp_df.index, columns=exp_df.columns)
    r_gc()
    return out


def normalize_ruv(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    k: int = 2,
    control_genes: tuple[str, ...] = DEFAULT_CONTROL_GENES,
    **kw,
) -> pd.DataFrame:
    """
    RUVg (Risso et al. 2014), using housekeeping genes as negative controls.

    Returns
    -------
    RUV-corrected expression matrix.

    Raises
    ------
    MethodNoOpError
        When fewer than 3 control genes are present, so no unwanted variation can be
        estimated: the job fails instead of writing its input back (plan 261214 Q4).
    """
    require_r_packages("09_ruv", ("RUVSeq",))
    ro = _ro()
    ruvseq, base = _importr("RUVSeq"), _importr("base")

    present = [gene for gene in control_genes if gene in exp_df.columns]
    if len(present) < 3:
        raise MethodNoOpError("09_ruv: fewer than 3 control genes present")

    counts = np.round(exp_df.values).astype(int).clip(0)
    r_counts = matrix_to_r(counts.T, exp_df.columns, exp_df.index)
    columns = list(exp_df.columns)
    ctrl_idx = ro.IntVector([columns.index(gene) + 1 for gene in present])

    ruv_obj = ruvseq.RUVg(r_counts, cIdx=ctrl_idx, k=k)
    normalized = as_numpy(ruv_obj.rx2("normalizedCounts"))
    out = pd.DataFrame(normalized.T, index=exp_df.index, columns=exp_df.columns)
    r_gc()
    return out


def normalize_mnn(
    exp_df: pd.DataFrame, ann_df: pd.DataFrame, *, batch_col: str, k: int = 20, **kw
) -> pd.DataFrame:
    """
    fastMNN (Haghverdi et al. 2018), inverse-projected from the corrected embedding.

    Returns
    -------
    MNN-corrected expression matrix.
    """
    require_r_packages("10_mnn", ("batchelor",))
    from sklearn.decomposition import PCA

    ro = _ro()
    batchelor, base = _importr("batchelor"), _importr("base")

    batches = ann_df.loc[exp_df.index, batch_col].astype(str)
    exp_in, _ = drop_na_genes(exp_df)
    exp_in = exp_in.clip(lower=0.0)
    r_mat = matrix_to_r(exp_in.T.to_numpy(), exp_in.columns, exp_in.index)

    result = batchelor.fastMNN(r_mat, batch=ro.StrVector(batches.values), k=k)
    embedding = as_numpy(ro.r["as.matrix"](ro.r["reducedDim"](result, "corrected")))

    pca = PCA(n_components=embedding.shape[1]).fit(exp_in.values)
    recovered = embedding @ pca.components_ + pca.mean_
    out = pd.DataFrame(recovered, index=exp_in.index, columns=exp_in.columns)
    r_gc()
    return out


def normalize_qsmooth(
    exp_df: pd.DataFrame, ann_df: pd.DataFrame, *, batch_col: str, **kw
) -> pd.DataFrame:
    """
    Smooth quantile normalization (Hicks et al. 2018).

    Returns
    -------
    qsmooth-normalized expression matrix.
    """
    require_r_packages("14_qsmooth", ("qsmooth",))
    ro = _ro()
    qsmooth, base = _importr("qsmooth"), _importr("base")

    groups = ann_df.loc[exp_df.index, batch_col].astype(str).values
    exp_in, _ = drop_na_genes(exp_df)
    r_mat = matrix_to_r(exp_in.T.to_numpy(), exp_in.columns, exp_in.index)

    qs_obj = qsmooth.qsmooth(r_mat, group_factor=ro.StrVector(groups))
    result = as_numpy(qsmooth.qsmoothData(qs_obj))
    out = pd.DataFrame(result.T, index=exp_in.index, columns=exp_in.columns)
    r_gc()
    return out


def normalize_tmm(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    method: str = "TMM",
    prior_count: float = 1.0,
    **kw,
) -> pd.DataFrame:
    """
    TMM normalization via edgeR (Robinson & Oshlack 2010). RNA-seq only.

    Returns
    -------
    log2-CPM after TMM scaling.
    """
    assert_rnaseq_only(ann_df.loc[exp_df.index], batch_col, "22_tmm")
    require_r_packages("22_tmm", ("edgeR",))
    edger, base = _importr("edgeR"), _importr("base")

    counts = np.round(exp_df.values).astype(int).clip(0)
    r_mat = matrix_to_r(counts.T, exp_df.columns, exp_df.index)
    dge = edger.calcNormFactors(edger.DGEList(counts=r_mat), method=method)
    result = as_numpy(edger.cpm(dge, log=True, prior_count=prior_count))
    out = pd.DataFrame(result.T, index=exp_df.index, columns=exp_df.columns)
    r_gc()
    return out


def normalize_vst(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    blind: bool = True,
    min_genes_for_vst: int = 1000,
    **kw,
) -> pd.DataFrame:
    """
    DESeq2 variance-stabilizing transformation (Love et al. 2014). RNA-seq only.

    ``vst()`` needs at least ``min_genes_for_vst`` genes for its subsetting step;
    below that DESeq2's exact transformation is used instead.

    Returns
    -------
    Variance-stabilized expression matrix.
    """
    assert_rnaseq_only(ann_df.loc[exp_df.index], batch_col, "23_vst")
    require_r_packages("23_vst", ("DESeq2",))
    ro = _ro()
    deseq2, base = _importr("DESeq2"), _importr("base")

    counts = np.round(exp_df.values).astype(int).clip(0)
    r_mat = matrix_to_r(counts.T, exp_df.columns, exp_df.index)
    col_data = ro.DataFrame({"sample": ro.StrVector(list(exp_df.index))})
    dds = deseq2.DESeqDataSetFromMatrix(
        countData=r_mat, colData=col_data, design=ro.Formula("~1")
    )
    vsd = (
        deseq2.vst(dds, blind=blind)
        if exp_df.shape[1] >= min_genes_for_vst
        else deseq2.varianceStabilizingTransformation(dds, blind=blind)
    )
    result = as_numpy(ro.r["assay"](vsd))
    out = pd.DataFrame(result.T, index=exp_df.index, columns=exp_df.columns)
    r_gc()
    return out


# ── File round-trip methods ───────────────────────────────────────────────────────


def _run_r(script: str) -> None:
    """Execute an R script string."""
    _ro().r(script)


def _read_result(path: str, method_name: str, hint: str = "") -> pd.DataFrame:
    """Read an R-produced CSV, raising a clear error when the script wrote nothing."""
    if not os.path.exists(path):
        raise RuntimeError(f"{method_name} produced no output. {hint}".strip())
    return pd.read_csv(path, index_col=0)


def _balanced_groups(sizes: list[int], n_groups: int) -> list[list[int]]:
    """
    Deal block positions to ``n_groups`` groups of about equal total size.

    Largest first, each to the group with the smallest total so far; within a group
    the positions keep their original order.

    Returns
    -------
    One list of block positions per non-empty group.
    """
    totals = [0] * n_groups
    members: list[list[int]] = [[] for _ in range(n_groups)]
    for position in sorted(range(len(sizes)), key=lambda i: (-sizes[i], i)):
        target = totals.index(min(totals))
        members[target].append(position)
        totals[target] += sizes[position]
    return [sorted(group) for group in members if group]


def _run_fsqn_groups(
    header: str, blocks: list[str], sizes: list[int], n_groups: int, td: str
) -> None:
    """
    Run FSQN batch blocks as ``n_groups`` parallel ``Rscript`` processes.

    Each process reads the reference once and runs its own share of the very same
    per-batch blocks the serial path runs in the embedded R, on the same files, so
    every ``out_<position>.csv`` is identical to the serial result (plan 261214, V9).
    Each R process is pinned to one BLAS / OpenMP thread: the parallelism is the
    processes. 222 batches took about 2 h one after another on 55,324 samples.

    Raises
    ------
    RuntimeError
        If any R process exits non-zero; its last output lines are in the message.
    """
    import subprocess
    from concurrent.futures import ThreadPoolExecutor

    rscript = os.path.join(os.environ.get("R_HOME", ""), "bin", "Rscript")
    if not os.path.exists(rscript):
        rscript = "Rscript"
    env = dict(os.environ)
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        env[var] = "1"

    scripts = []
    for index, group in enumerate(_balanced_groups(sizes, n_groups)):
        path = os.path.join(td, f"fsqn_group_{index:03d}.R")
        with open(path, "w") as handle:
            handle.write(header + "".join(blocks[position] for position in group))
        scripts.append(path)

    def run(path: str) -> None:
        done = subprocess.run(
            [rscript, "--no-save", "--no-restore", path],
            env=env,
            capture_output=True,
            text=True,
        )
        if done.returncode != 0:
            tail = "\n".join((done.stdout + done.stderr).splitlines()[-20:])
            raise RuntimeError(f"16_fsqn_r: {os.path.basename(path)} failed:\n{tail}")

    with ThreadPoolExecutor(max_workers=len(scripts)) as pool:
        for future in [pool.submit(run, path) for path in scripts]:
            future.result()


def normalize_fsqn_r(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    target_group: str | None = None,
    **kw,
) -> pd.DataFrame:
    """
    FSQN via the original R package (Franks et al. 2018).

    Each non-reference batch is normalized independently against the reference batch,
    in samples x genes orientation, which is what FSQN expects. Reference samples pass
    through unchanged. With no reference present this degenerates to per-gene quantile
    normalization over all samples.

    With more than one worker thread (``OMP_NUM_THREADS``), the batches are split into
    that many groups run as parallel ``Rscript`` processes; each batch is computed
    exactly as in the serial path, so the result is identical.

    Returns
    -------
    FSQN-normalized expression matrix.
    """
    require_r_packages("16_fsqn_r", ("FSQN",))
    exp_in, _ = drop_na_genes(exp_df)
    groups = ann_df.loc[exp_in.index, batch_col].astype(str)
    use_reference = target_group is not None and target_group in groups.values

    with tempfile.TemporaryDirectory() as td:
        ref_path = os.path.join(td, "ref.csv")
        out_path = os.path.join(td, "out_0000.csv")

        if not use_reference:
            query_path = os.path.join(td, "query.csv")
            exp_in.to_csv(ref_path)
            exp_in.to_csv(query_path)
            _run_r(f"""
                library(FSQN)
                ref   <- as.matrix(read.csv({r_literal(ref_path)}, row.names=1,
                                            check.names=FALSE))
                query <- as.matrix(read.csv({r_literal(query_path)}, row.names=1,
                                            check.names=FALSE))
                out   <- quantileNormalizeByFeature(query, ref)
                if (is.null(out)) stop("quantileNormalizeByFeature returned NULL")
                write.csv(out, {r_literal(out_path)}, row.names=TRUE)
                """)
            result = _read_result(out_path, "16_fsqn_r")
            r_gc()
            return result.reindex(exp_df.index)

        reference = exp_in.loc[groups == target_group]
        reference.to_csv(ref_path)
        non_reference = [b for b in groups.unique() if b != target_group]

        blocks = []
        for position, batch in enumerate(non_reference):
            query_path = os.path.join(td, f"query_{position:04d}.csv")
            batch_out = os.path.join(td, f"out_{position:04d}.csv")
            exp_in.loc[groups == batch].to_csv(query_path)
            blocks.append(f"""
                query <- as.matrix(read.csv({r_literal(query_path)}, row.names=1,
                                            check.names=FALSE))
                if (ncol(query) != n_ref_genes) stop("FSQN gene count mismatch")
                out <- quantileNormalizeByFeature(query, ref)
                if (is.null(out)) stop("quantileNormalizeByFeature returned NULL")
                write.csv(out, {r_literal(batch_out)}, row.names=TRUE)
                """)

        header = f"""
            library(FSQN)
            ref         <- as.matrix(read.csv({r_literal(ref_path)}, row.names=1,
                                              check.names=FALSE))
            n_ref_genes <- ncol(ref)
            """
        sizes = [int((groups == batch).sum()) for batch in non_reference]
        n_groups = min(worker_threads(), len(blocks))
        if n_groups <= 1:
            _run_r(header + "".join(blocks))
        else:
            _run_fsqn_groups(header, blocks, sizes, n_groups, td)

        parts = [reference]
        for position, batch in enumerate(non_reference):
            parts.append(
                _read_result(
                    os.path.join(td, f"out_{position:04d}.csv"),
                    "16_fsqn_r",
                    f"(batch {batch!r})",
                )
            )

    r_gc()
    return pd.concat(parts).reindex(exp_df.index)


def normalize_tdm(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    target_group: str | None = None,
    log_target: bool = False,
    **kw,
) -> pd.DataFrame:
    """
    Training Distribution Matching (Thompson et al. 2016).

    Returns
    -------
    TDM-normalized expression matrix.
    """
    require_r_packages("19_tdm", ("TDM",))
    groups = ann_df.loc[exp_df.index, batch_col].astype(str)
    exp_in, _ = drop_na_genes(exp_df)
    target_mask = (
        groups == target_group
        if target_group is not None and target_group in groups.values
        else pd.Series(True, index=exp_in.index)
    )

    with tempfile.TemporaryDirectory() as td:
        ref_path = os.path.join(td, "ref.tsv")
        query_path = os.path.join(td, "query.tsv")
        out_path = os.path.join(td, "out.tsv")

        for frame, path in ((exp_in.loc[target_mask], ref_path), (exp_in, query_path)):
            table = frame.T.copy()
            table.index.name = "gene"
            table.reset_index().to_csv(path, sep="\t", index=False)

        _run_r(f"""
            library(TDM)
            result <- tdm_transform(file={r_literal(query_path)},
                                    ref_file={r_literal(ref_path)},
                                    log_target={r_literal(log_target)})
            write.table(result, {r_literal(out_path)}, sep="\\t",
                        row.names=FALSE, quote=FALSE)
            """)
        if not os.path.exists(out_path):
            raise RuntimeError("19_tdm produced no output")
        result = pd.read_csv(out_path, sep="\t")

    result = result.drop(columns=[result.columns[0]])
    r_gc()
    return pd.DataFrame(
        result.values.T.astype(float), index=exp_in.index, columns=exp_in.columns
    ).reindex(exp_df.index)


def normalize_harmonizr(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    algorithm: str = "ComBat",
    combat_mode: int = 2,
    **kw,
) -> pd.DataFrame:
    """
    HarmonizR (Voss et al. 2022): NA-aware ComBat/limma over matrix blocks.

    ``combat_mode`` defaults to 2, not to HarmonizR's own 1. Modes 1 and 3 are the two
    with ``mean.only = FALSE``, and on a matrix without missing values both write an
    *empty* output file rather than raising — measured at 200x80 with 3 batches, on
    exponential and normal data alike. Modes 2 and 4 return every gene. The cost is that
    ComBat adjusts location only, which is why the parameter is exposed rather than
    silently chosen.

    Returns
    -------
    HarmonizR-corrected expression matrix.
    """
    require_r_packages("21_harmonizr", ("HarmonizR",))
    batches = ann_df.loc[exp_df.index, batch_col].astype(str)
    batch_ints = batches.map({b: i + 1 for i, b in enumerate(batches.unique())})

    with tempfile.TemporaryDirectory() as td:
        data_path = os.path.join(td, "data.tsv")
        desc_path = os.path.join(td, "description.csv")
        out_base = os.path.join(td, "out")

        exp_df.T.to_csv(data_path, sep="\t")
        pd.DataFrame(
            {"ID": exp_df.index, "batch": batches.values, "sample": batch_ints.values}
        ).to_csv(desc_path, index=False)

        _run_r(f"""
            library(HarmonizR)
            harmonizR(data_as_input={r_literal(data_path)},
                      description_as_input={r_literal(desc_path)},
                      algorithm={r_literal(algorithm)},
                      ComBat_mode={r_literal(int(combat_mode))},
                      output_file={r_literal(out_base)},
                      plot=FALSE, verbosity=0)
            """)
        out_path = out_base + ".tsv"
        if not os.path.exists(out_path):
            raise RuntimeError("21_harmonizr produced no output")
        result = pd.read_csv(out_path, sep="\t", index_col=0)
        # HarmonizR signals "every block yielded nothing" by writing a three-byte file,
        # not by raising. Returning that as a result gave an empty matrix downstream.
        if result.empty:
            raise RuntimeError(
                "21_harmonizr produced an empty result. HarmonizR writes an empty file "
                "rather than raising when its ComBat blocks yield nothing; "
                f"combat_mode={combat_mode} may not suit this matrix (modes 1 and 3 "
                "return nothing on data without missing values)."
            )

    r_gc()
    return result.T.reindex(exp_df.index)


def normalize_dwd(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    target_group: str | None = None,
    min_batch_size: int = 5,
    expon: float = 1.0,
    **kw,
) -> pd.DataFrame:
    """
    DWD per-batch projection via DWDLargeR (Qing & Marron 2018).

    ``genDWD`` requires ``X``, ``y``, ``C`` and ``expon``, none of which have defaults.
    An earlier version passed only ``X`` and ``y``, so every call raised and every batch
    fell through the error handler — which printed a message and returned the *input*
    unchanged. That is why the handler below now fails the run instead of reporting it.

    Returns
    -------
    DWD-corrected expression matrix.
    """
    require_r_packages("27_dwd", ("DWDLargeR",))
    exp_in, _ = drop_na_genes(exp_df)
    groups = ann_df.loc[exp_in.index, batch_col].astype(str)
    reference = (
        target_group
        if target_group is not None and target_group in groups.values
        else groups.iloc[0]
    )

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.T.to_csv(exp_path)
        groups.rename("batch").to_csv(ann_path)

        _run_r(f"""
            library(DWDLargeR)
            library(Matrix)
            exp_mat   <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1,
                                            check.names=FALSE))
            ann_df    <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            batches   <- ann_df[colnames(exp_mat), "batch"]
            ref_label <- {r_literal(str(reference))}

            ref_mask <- batches == ref_label
            if (sum(ref_mask, na.rm=TRUE) == 0) ref_mask <- rep(TRUE, ncol(exp_mat))
            X_ref  <- exp_mat[, ref_mask, drop=FALSE]
            result <- exp_mat
            failed <- character(0)

            for (b in setdiff(unique(batches), ref_label)) {{
                batch_mask <- batches == b
                if (sum(batch_mask) < {int(min_batch_size)}) next
                X_batch    <- exp_mat[, batch_mask, drop=FALSE]
                X_combined <- cbind(X_ref, X_batch)
                y <- c(rep(1, ncol(X_ref)), rep(-1, ncol(X_batch)))
                tryCatch({{
                    # genDWD reaches into its argument with `@`, so a base matrix dies
                    # with "no applicable method for `@`". It needs an S4 Matrix.
                    X_sparse <- Matrix(X_combined, sparse = TRUE)
                    C   <- penaltyParameter(X_sparse, y, expon = {r_literal(expon)})
                    sol <- genDWD(X = X_sparse, y = y, C = C,
                                  expon = {r_literal(expon)})
                    # `w` is the separating direction, one entry per gene; `beta` is the
                    # scalar intercept. Preferring beta gave a length-1 "direction" and a
                    # uniform shift.
                    w   <- as.numeric(sol$w)
                    shift <- mean(as.numeric(t(X_ref) %*% w)) -
                             mean(as.numeric(t(X_batch) %*% w))
                    result[, batch_mask] <- X_batch + shift * w
                }}, error = function(e) {{
                    failed <<- c(failed, b)
                    message("DWD failed for batch '", b, "': ", conditionMessage(e))
                }})
            }}

            # Without this the function returns `result` with those columns still equal
            # to the input, and a matrix that was never corrected passes every downstream
            # check. A method that cannot run must not occupy a benchmark column.
            if (length(failed)) {{
                stop("27_dwd left ", length(failed), " batch(es) uncorrected: ",
                     paste(failed, collapse=", "))
            }}
            write.csv(result, {r_literal(out_path)})
            """)
        result = _read_result(out_path, "27_dwd", "Install DWDLargeR.")

    r_gc()
    return result.T.reindex(exp_df.index)


def normalize_npn(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    npn_func: str = "truncation",
    **kw,
) -> pd.DataFrame:
    """
    Nonparanormal transform per batch via ``huge::huge.npn`` (Liu et al. 2009).

    Every gene's marginal becomes standard normal within each batch, which removes
    between-batch mean and variance shifts without needing a reference.

    Returns
    -------
    NPN-normalized expression matrix.
    """
    require_r_packages("28_npn", ("huge",))
    exp_in, _ = drop_na_genes(exp_df)

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.to_csv(exp_path)
        ann_df.loc[exp_in.index, [batch_col]].to_csv(ann_path)

        _run_r(f"""
            library(huge)
            exp_mat <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1))
            ann_df  <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            batches <- as.character(ann_df[rownames(exp_mat), {r_literal(batch_col)}])
            result  <- exp_mat
            for (b in unique(batches)) {{
                mask <- batches == b
                result[mask, ] <- huge.npn(exp_mat[mask, , drop=FALSE],
                                           npn.func={r_literal(npn_func)},
                                           verbose=FALSE)
            }}
            write.csv(as.data.frame(result), {r_literal(out_path)})
            """)
        result = _read_result(out_path, "28_npn", "Install huge.")

    r_gc()
    return result.reindex(exp_df.index)


def normalize_combat_ref(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    bio_col: str,
    target_group: str | None = None,
    **kw,
) -> pd.DataFrame:
    """
    M-ComBat: ComBat anchored to a reference batch rather than the global mean.

    Returns
    -------
    Reference-anchored ComBat expression matrix.
    """
    require_r_packages("29_combat_ref", ("sva",))
    exp_in, _ = drop_na_genes(exp_df)
    groups = ann_df.loc[exp_in.index, batch_col].astype(str)
    use_reference = target_group is not None and target_group in groups.values

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.T.to_csv(exp_path)
        ann_df.loc[exp_in.index, [batch_col, bio_col]].fillna("Unknown").to_csv(
            ann_path
        )

        ref_arg = f", ref.batch={r_literal(target_group)}" if use_reference else ""
        _run_r(f"""
            library(sva)
            exp_mat <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1,
                                          check.names=FALSE))
            ann_df  <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            batches <- as.character(ann_df[colnames(exp_mat), {r_literal(batch_col)}])
            bio     <- as.character(ann_df[colnames(exp_mat), {r_literal(bio_col)}])
            mod     <- model.matrix(~ bio)
            result  <- ComBat(dat=exp_mat, batch=batches, mod=mod{ref_arg})
            write.csv(as.data.frame(result), {r_literal(out_path)})
            """)
        result = _read_result(out_path, "29_combat_ref", "Check the sva package.")

    r_gc()
    return result.T.reindex(exp_df.index)


def normalize_ruv3prps(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    bio_col: str,
    k_factors: int = 5,
    min_cell_size: int = 2,
    **kw,
) -> pd.DataFrame:
    """
    RUV-III with pseudo-replicate pseudo-samples (Molania et al. 2022).

    Each (biology x batch) cell with enough samples contributes its mean as a
    pseudo-replicate, giving RUV-III the replicate structure it needs.

    Returns
    -------
    RUV-III-PRPS corrected expression matrix.
    """
    require_r_packages("31_ruv3prps", ("ruv",))
    exp_in, _ = drop_na_genes(exp_df)

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.to_csv(exp_path)
        ann_df.loc[exp_in.index, [batch_col, bio_col]].to_csv(ann_path)

        _run_r(f"""
            library(ruv)
            Y       <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1))
            ann_df  <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            batches <- as.character(ann_df[rownames(Y), {r_literal(batch_col)}])
            bio     <- as.character(ann_df[rownames(Y), {r_literal(bio_col)}])
            cells   <- paste(bio, batches, sep="__")
            valid   <- names(which(table(cells) >= {int(min_cell_size)}))

            if (length(valid) == 0) {{
                write.csv(as.data.frame(Y), {r_literal(out_path)})
            }} else {{
                pseudo <- do.call(rbind, lapply(valid, function(cell) {{
                    colMeans(Y[cells == cell, , drop=FALSE])
                }}))
                rownames(pseudo) <- paste0("pseudo__", valid)
                Y_aug  <- rbind(Y, pseudo)
                n_orig <- nrow(Y)
                M <- matrix(0L, nrow=nrow(Y_aug), ncol=length(valid))
                for (j in seq_along(valid)) {{
                    M[c(which(cells == valid[j]), n_orig + j), j] <- 1L
                }}
                k <- max(1L, min({int(k_factors)}, length(valid) - 1L))
                fit  <- RUVIII(Y=Y_aug, M=M, ctl=rep(TRUE, ncol(Y_aug)), k=k)
                newY <- if (is.list(fit)) {{
                    if (!is.null(fit$newY)) fit$newY else fit$corrY
                }} else fit
                result <- newY[seq_len(n_orig), , drop=FALSE]
                rownames(result) <- rownames(Y)
                write.csv(as.data.frame(result), {r_literal(out_path)})
            }}
            """)
        result = _read_result(out_path, "31_ruv3prps", "Check the ruv package.")

    r_gc()
    return result.reindex(exp_df.index)


def normalize_amdbnorm(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    target_group: str | None = None,
    poly_degree: int = 9,
    n_dist_points: int = 500,
    **kw,
) -> pd.DataFrame:
    """
    AMDBNorm: fit a polynomial to the reference batch distribution and correct toward it.

    Returns
    -------
    AMDBNorm-corrected expression matrix.
    """
    require_r_packages("33_amdbnorm", ("AMDBNorm", "DBNorm"))
    exp_in, _ = drop_na_genes(exp_df)
    groups = ann_df.loc[exp_in.index, batch_col].astype(str)
    reference = (
        target_group
        if target_group is not None and target_group in groups.values
        else groups.iloc[0]
    )

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.T.to_csv(exp_path)
        groups.rename("batch").to_csv(ann_path)

        _run_r(f"""
            library(AMDBNorm); library(DBNorm); library(reshape2)
            exp_mat   <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1,
                                            check.names=FALSE))
            batches   <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)[
                             colnames(exp_mat), "batch"]
            ref_label <- {r_literal(str(reference))}
            ref_mat   <- exp_mat[, batches == ref_label, drop=FALSE]

            dis <- DBNorm::genDistData(na.omit(melt(ref_mat)[, 3]),
                                       {int(n_dist_points)})
            fit <- DBNorm::polyFit(dis, {int(poly_degree)})

            result <- ref_mat
            for (b in setdiff(unique(batches), ref_label)) {{
                corrected <- AMDBNorm(data=exp_mat[, batches == b, drop=FALSE],
                                      ref_batch=ref_mat, fit=fit)
                result    <- cbind(result, corrected)
            }}
            write.csv(as.data.frame(result[, colnames(exp_mat)]), {r_literal(out_path)})
            """)
        result = _read_result(
            out_path, "33_amdbnorm", "Install AMDBNorm and DBNorm from GitHub."
        )

    r_gc()
    return result.T.reindex(exp_df.index)


def normalize_arsyn(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    bio_col: str,
    norm: str = "n",
    logtransf: bool = False,
    **kw,
) -> pd.DataFrame:
    """
    ARSyN: ANOVA-ASCA removal of the batch component (NOISeq).

    Returns
    -------
    ARSyN-corrected expression matrix.
    """
    require_r_packages("34_arsyn", ("NOISeq",))
    exp_in, _ = drop_na_genes(exp_df)

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.T.to_csv(exp_path)
        ann_df.loc[exp_in.index, [batch_col, bio_col]].fillna("Unknown").to_csv(
            ann_path
        )

        _run_r(f"""
            library(NOISeq)
            exp_mat <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1))
            ann_df  <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            factors <- data.frame(
                Batch     = as.character(ann_df[colnames(exp_mat),
                                                {r_literal(batch_col)}]),
                Condition = as.character(ann_df[colnames(exp_mat),
                                                {r_literal(bio_col)}]),
                row.names = colnames(exp_mat))
            mydata   <- readData(data=exp_mat, factors=factors)
            myresult <- ARSyNseq(mydata, factor="Batch", norm={r_literal(norm)},
                                 logtransf={r_literal(logtransf)})
            write.csv(as.data.frame(assayData(myresult)$exprs), {r_literal(out_path)})
            """)
        result = _read_result(out_path, "34_arsyn", "Check the NOISeq package.")

    r_gc()
    return result.T.reindex(exp_df.index)


def normalize_fabatch(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    bio_col: str,
    target_col: str | None = None,
    **kw,
) -> pd.DataFrame:
    """
    FAbatch factor-adjustment batch correction, via ``bapred::fabatch``.

    Repaired from the donor, which called ``fabatch(xtr=, ytr=, type="among")`` and read
    ``$adj.data``. None of those exist in bapred: R raised "unused arguments", the
    surrounding ``tryCatch`` caught it, and the *uncorrected* matrix was written out and
    scored as though it had been corrected. The real signature is
    Every annotation is read with ``check.names=FALSE``. Without it R renames any column
    that is not a syntactic name — ``__target__`` becomes ``X__target__``, and so would a
    user column called ``Cell type`` or ``1st_batch`` — and the subsequent lookup returns
    an *empty* vector rather than raising, so the method fails much later with a message
    about something else. Column names come from the user here and can be anything.

    ``fabatch(x, y, batch)`` returning ``$xadj``, and there is no fallback here — a
    failure is a failure.

    ``bapred`` structurally requires a **two-level** target, so this raises
    ``NotImplementedError`` when the target column has any other number of levels. That
    is an honest skip; auto-binarizing would silently change the question being asked.

    Parameters
    ----------
    target_col
        Annotation column supplying the binary target. Defaults to the biology column.

    Returns
    -------
    FAbatch-corrected expression matrix.
    """
    require_r_packages("37_fabatch", ("bapred",))
    exp_in, _ = drop_na_genes(exp_df)
    resolved_target = target_col or bio_col

    if resolved_target not in ann_df.columns:
        raise NotImplementedError(
            f"37_fabatch: target column {resolved_target!r} is not in the annotation."
        )

    target = ann_df.loc[exp_in.index, resolved_target].fillna("Unknown").astype(str)
    n_levels = target.nunique()
    if n_levels != 2:
        raise NotImplementedError(
            f"37_fabatch needs a two-level target, but {resolved_target!r} has "
            f"{n_levels} level(s). Point --fabatch-target-col at a binary column, or "
            "exclude this method from the run."
        )

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.T.to_csv(exp_path)
        frame = ann_df.loc[exp_in.index, [batch_col]].copy()
        frame["__target__"] = target
        frame.to_csv(ann_path)

        _run_r(f"""
            library(bapred)
            exp_mat <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1,
                                          check.names=FALSE))
            ann_df  <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            batches <- as.factor(ann_df[colnames(exp_mat), {r_literal(batch_col)}])
            y       <- as.factor(ann_df[colnames(exp_mat), "__target__"])

            res    <- fabatch(x = t(exp_mat), y = y, batch = batches)
            result <- t(res$xadj)
            write.csv(as.data.frame(result), {r_literal(out_path)})
            """)
        result = _read_result(
            out_path, "37_fabatch", "Install bapred from CRAN (BiocManager::install)."
        )

    r_gc()
    return result.T.reindex(exp_df.index)


def normalize_harman(
    exp_df: pd.DataFrame,
    ann_df: pd.DataFrame,
    *,
    batch_col: str,
    bio_col: str,
    limit: float = 0.1,
    **kw,
) -> pd.DataFrame:
    """
    Harman: PCA-based correction with an overcorrection constraint.

    Returns
    -------
    Harman-corrected expression matrix.
    """
    require_r_packages("38_harman", ("Harman",))
    exp_in, _ = drop_na_genes(exp_df)

    with tempfile.TemporaryDirectory() as td:
        exp_path = os.path.join(td, "exp.csv")
        ann_path = os.path.join(td, "ann.csv")
        out_path = os.path.join(td, "out.csv")

        exp_in.T.to_csv(exp_path)
        ann_df.loc[exp_in.index, [batch_col, bio_col]].fillna("Unknown").to_csv(
            ann_path
        )

        _run_r(f"""
            library(Harman)
            exp_mat <- as.matrix(read.csv({r_literal(exp_path)}, row.names=1))
            ann_df  <- read.csv({r_literal(ann_path)}, row.names=1, check.names=FALSE)
            batches <- as.character(ann_df[colnames(exp_mat), {r_literal(batch_col)}])
            bio     <- as.character(ann_df[colnames(exp_mat), {r_literal(bio_col)}])
            pc      <- harman(exp_mat, expt=bio, batch=batches,
                              {r_arglist({"limit": limit})})
            write.csv(as.data.frame(reconstructData(pc)), {r_literal(out_path)})
            """)
        result = _read_result(out_path, "38_harman", "Check the Harman package.")

    r_gc()
    return result.T.reindex(exp_df.index)
