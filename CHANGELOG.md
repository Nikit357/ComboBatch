# Changelog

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
