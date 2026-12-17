# CLAUDE.md — `combobatch/methods/`

## Contract every method obeys

```python
normalize_<name>(exp_df, ann_df, *, batch_col, bio_col=None, **hyperparams) -> pd.DataFrame
```

`exp_df` is samples × genes; the return value is the same shape and index order. Registering
a method means adding one `MethodSpec` to `METHOD_REGISTRY` — nothing else, anywhere.

## Invariants

- **Declare every hyperparameter.** `MethodSpec.hyperparams` is what the CLI validates
  against, what `docs/HYPERPARAMETERS.md` is generated from, and what
  `tests/unit/test_registry.py` cross-checks against the function signature. A parameter the
  function accepts but does not declare is invisible and will never be reachable — that is
  precisely the bug this package exists to fix.
- **Never read the value of an R expression that returns invisibly.** rpy2 3.6 maps an
  invisible result to `None`, so `ro.r("requireNamespace(...)")[0]` raises `TypeError` —
  for an installed package and a missing one alike. Use `isinstalled`, or force
  visibility with `isTRUE(...)`. Assignments and `library()` are invisible too.
- **Read every annotation with `check.names=FALSE`.** R renames columns that are not
  syntactic names, and the subsequent lookup returns an *empty vector* rather than
  raising — `37_fabatch` failed several steps later, complaining about something else.
  Column names come from the user and can be anything.
- **An R error handler must record or re-raise, never only print.** `27_dwd`'s
  `tryCatch(..., error = function(e) message(...))` left every batch uncorrected and
  returned the input as a successful result. `tests/unit/test_r_snippets.py` pins this.
- **`r_arglist()` is the R-injection boundary.** R snippets are f-string-interpolated, so
  every value crossing into R goes through `r_arglist`, which rejects anything that is not a
  scalar or a list of scalars. Never interpolate a raw user value into an R string.
- **No hardcoded R-side arguments.** The donor code froze values like `polyFit(dis, 9)` and
  `RUVIII(k=5)` inside the R string, making them unreachable. Expose them as `HyperParam`s.
- **`target_group` defaults to `None`**, resolved by `resolve_reference_batch()` to the
  largest batch. Never default it to a dataset-specific batch name.
- **Availability is declared, not discovered.** `requires_r`, `r_packages`,
  `requires_octave` and `rnaseq_only` let the dispatcher preflight once at startup instead
  of failing hundreds of jobs in.
- **No samples x samples matrix in a new R method.** At 55,324 samples one n x n double
  matrix is 24.5 GB and R allocates it in one step; `sva::num.sv` / `sva::sva` hold
  about 13 of them and OOM-killed the h230 pod (plan h230 261216). `04_sva` keeps
  calling `sva` as published (byte-identical to 0.1.3, source hash pinned in
  `tests/unit/test_sva_lean.py`; Daniil, plan h230 261217); `40_sva_lean`
  (`_SVA_LEAN_R`) applies the hat matrix through the design matrix in sample blocks and
  takes singular values / vectors from the genes x genes Gram matrix. Report R's
  "cannot allocate" through `raise_if_out_of_memory` (a `MemoryError` is retried; a
  `MethodNoOpError` is not). Seed R before any `sample()`.
- **SVA's IRW degenerates on large cohorts.** When every gene tracks biology (4,688
  FFPE samples: all biology p < 1e-8) every IRW weight is 0 and the weighted matrix is
  zero: `04_sva` then regresses out an arbitrary basis; `40_sva_lean` detects it (fewer
  than `n.sv` weighted genes) and uses the residual principal components or fails
  (`on_degenerate`). Never compare two SVA outputs without checking `n_weighted` first.

## Adding a method

1. Implement `normalize_<name>` in `python_methods.py` or `r_methods.py`.
2. Add a `MethodSpec` to `METHOD_REGISTRY` with full `hyperparams` and a citation.
3. That is all — CLI lists, docs and tests pick it up automatically.
