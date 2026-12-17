# Changelog

## 0.1.5 — 2026-12-17

`04_sva` is the published SVA again; the lean SVA is a method of its own, `40_sva_lean`
(expression 2_3_0 harmonization, plan h230 261217). Every other method is bit-identical
to 0.1.4 and 0.1.3.

- **`04_sva` restored to 0.1.3, byte for byte**: `sva::num.sv` + `sva::sva` +
  `limma::removeBatchEffect`, no `engine`, no `seed`, R errors as `MethodNoOpError`. A
  unit test pins its source to the 0.1.3 hash.
- **New `40_sva_lean`**: the 0.1.4 lean engine (no samples x samples matrix; 57.9 GB
  instead of ~330 GB at 55,324 samples), seeded (`seed`, default 42), R out of memory as
  `MemoryError`, plus three cases `sva` does not handle:
  - genes constant over all samples are left out of the surrogate variable fit and
    returned unchanged (`sva`'s F test is 0/0 there and `edge.lfdr` stops: 29 all-zero
    IGHD segments in a 22,619-sample RNA-seq set);
  - **the IRW weights vanish when every gene tracks biology.** On 4,688 FFPE samples
    every gene had a biology p-value < 1e-8, so `pprob = pprob.gam * (1 - pprob.b)` was
    0 for all 16,156 genes from the first iteration, and the "top vectors" of the zero
    matrix are arbitrary (`sva` returns whatever `svd()` gives; 0.1.4's lean engine a
    different arbitrary basis, which is why it disagreed with legacy by up to 23 log2
    units). `40_sva_lean` stops the IRW when fewer than `n.sv` genes keep a weight and,
    with `on_degenerate: residual` (default), regresses out the last defined vectors
    (the residual principal components at iteration 1), with a warning in the log;
    `on_degenerate: fail` raises `MethodNoOpError`;
  - a weighted matrix of rank below `n.sv` in the genes x genes route stops with an
    error instead of dividing by a zero singular value (NaN vectors).
- Symmetric eigensolver for the top vectors in both routes.

## 0.1.4 — 2026-12-16

`04_sva` without samples x samples matrices (expression 2_3_0 harmonization, plan h230
261216). Every other method is bit-identical to 0.1.3.

- **Lean SVA engine (new default, `engine: lean`).** `sva::num.sv` ("be") and
  `sva::sva` (`irwsva.build`, `f.pvalue`) build about 13 dense n x n matrices; at 55,324
  samples each is 24.5 GB, one job needed ~330 GB with rises of 120-170 GB within 10 s,
  and the container OOM killed the whole pod three times. The lean engine computes the
  same algorithm through the design matrix (hat matrix applied in blocks of 4,096
  samples) and the genes x genes Gram matrix (singular values, top right vectors): same
  quantities, same RNG draws, same `n.sv`; the corrected matrix matches legacy to
  ~1e-10 relative. Measured at 55,324 x 17,269: peak 57.9 GB, 3 h 7 min.
  `engine: legacy` keeps the published calls for comparisons.
- **Seeded SVA (`seed`, default 42).** ComboBatch never seeded R, so `num.sv`'s 20
  permutations, and with them `n.sv`, could change between runs.
- **R out of memory is a memory failure.** "cannot allocate vector of size ..." in
  `04_sva` raises `MemoryError` (`rinterop.raise_if_out_of_memory`), so a scheduler can
  retry it with a larger budget, instead of `MethodNoOpError`.
- **Raw input released after `prepare()`.** `run_one_combination` dropped its reference
  only at the end of the job; with a cached imputation the raw matrix (7.7 GB in h230)
  stayed in memory for nothing.
- Defaults never enter the output key, so existing `04_sva` keys are unchanged.

## 0.1.3 — 2026-12-15

A finished job always exits (expression 2_3_0 harmonization, plan h230 261215).
Harmonized matrices and metric values are bit-identical to 0.1.2: only process
management changes.

- **Hung workers after a D1 timeout.** On a 20,000-sample run, 3 of 5 jobs whose D1
  `COHORT_LABEL` column ran out of its 1-h budget wrote their sidecar, logged `-> ok`,
  and never exited: the D1 loky pool survived `shutdown(kill_workers=True)` (8 idle
  workers with exactly 1 h of CPU each), and the dispatcher waited for the 7-day
  timeout. The cause could not be reproduced on small inputs; three guards now cover it:
  - `metrics.parallel.ordered_map` kills its pool's workers by PID at the deadline and
    after every shutdown (`procutil.kill_pids`).
  - `combobatch run` ends with `procutil.hard_exit` (flush logs, kill descendants,
    `os._exit`) through the new entry point `cli.main.entry`, used by the console
    script and `python -m combobatch`; `cli.main.main` is unchanged.
  - `combobatch dispatch` reaps a worker that logged its result and wrote its out-json
    but is still alive 120 s later (`REAPED` warning, the job counts by its rows), and a
    timeout now kills the whole process tree, not only the worker.
- **`kill -USR1 <pid>`** on a `combobatch run` worker prints every thread's Python stack
  into its log (`faulthandler`).

## 0.1.2 — 2026-12-14

Fixes from the 55,324-sample run (expression 2_3_0 harmonization, plan 261214).
Harmonized matrices and metric values are bit-identical to 0.1.1, with two intended
exceptions named below (D1 columns that timed out together; no-op jobs now fail).

- **Matrices reach R as one R matrix** (`rinterop.matrix_to_r`). The pandas2ri
  data.frame route protected one R object per column, and R aborted with
  "protect(): protection stack overflow" (exit 2) above ~25,000 columns: `03_limma`,
  `04_sva`, `05_combat`, `06_combat_seq`, `09_ruv`, `10_mnn`, `14_qsmooth`, `22_tmm`,
  `23_vst` could not run on more than ~25,000 samples. The softimpute imputer used the
  same route with genes as columns. The new route hands R the same doubles (integer
  counts stay an R integer matrix).
- **Memory refusal exits 75**, no longer 2 (`EXIT_INSUFFICIENT_MEMORY`). R's fatal error
  and argparse usage errors exit 2, and the dispatcher reported them as "exited for
  want of memory". It now says "refused to start: not enough free memory" for 75 and
  names exit 2 as an R fatal or usage error.
- **A method that returns its input fails the job** (`methods.base.MethodNoOpError`).
  `04_sva` raises it when `num.sv` finds no surrogate variable or `sva()` /
  `removeBatchEffect()` fail; `09_ruv` with fewer than 3 control genes. Until 0.1.2
  both silently returned the input, which was written as a corrected matrix. In
  addition, `run_one_combination` fails any method other than `01_raw` whose output
  equals its input exactly (`_unchanged`, compared in row blocks).
  Consequence: a method with nothing to do fails too — e.g. `02_median_scaling` on a
  subset with a single batch (two best-approach example configs on the example data;
  `tests/e2e` now overrides them with `17_quantile`).
- **`16_fsqn_r` runs its batches in parallel `Rscript` processes** when the worker has
  more than one thread (`OMP_NUM_THREADS`): the same per-batch R code on the same files,
  so the result is identical; with one thread the embedded-R path is unchanged.
- **Metric groups A, B and D run their loops over the worker's threads** in loky
  processes (`metrics/parallel.py`): per-column ANOVAs and DSC permutation blocks (A),
  CMS tests (B), KS pairs (D1) and within-batch KS (D2). Results are combined in the
  serial order, so every value is `==` the serial one. Runs below 5,000 samples stay
  serial (`PARALLEL_MIN_SAMPLES`).
- **D1 has a time budget per column** (`timeout_s`, default 3,600 s each). A column
  that exceeds it records NaN and `error_D1_<col> = "timeout"`; the other columns keep
  their values. `error_D1` remains as a summary (`"<col>: timeout; …"`). Until 0.1.2
  one budget covered all columns, and one slow column wiped them all out.
- `dispatch_cmd.worker_command` is public (the private name remains as an alias).

## 0.1.1 — 2026-12-13

Fixes found on the first large run (expression 2_3_0 harmonization, 55,324 samples).
Harmonized values are unchanged by every item below; only the job plumbing changes.

- **Imputation cache is Parquet** (`prepared/{key}.parquet`, `harmonize.PREPARED_SUFFIX`,
  `harmonize.prepared_keys()`). The gzipped TSV cache re-parsed printed decimals, so a job
  that reused it got inputs up to 1 ulp (float64) or ~6e-8 relative (float32) away from
  a job that imputed in memory. Parquet keeps dtype and bits. Old `.tsv.gz` caches are
  ignored. Output matrices stay `.tsv.gz`.
- **S3 uploads are multipart** (`S3Backend.write_bytes` → `upload_fileobj`): a single
  `put_object` is capped at 5 GB.
- **`dispatch --threads` reaches the workers**: passed as `--threads` and set in each
  worker's environment (`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, …), because
  `pin_threads()` never overrides a variable a pod already exports.
- **Metric group F** fits `~ (1|batch) + (1|bio) + (1|cohort)` on at most 10,000 samples
  (drawn per batch in proportion); the donor's fixed-effects model of every metric column
  was rank deficient on nested annotation columns and failed. New key
  `vp_n_samples_used`; `vp_median_<col>` is NaN for columns outside the model.

## 0.1.0 — 2026-08-30

First release (image `ghcr.io/nikit357/combobatch:20260830`).
