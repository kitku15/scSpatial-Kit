# MAD QC Threshold Changes

This note summarizes the MAD-based and per-sample QC changes on branch
`feature/mad-qc-thresholds`. The changes are currently uncommitted.

## Configuration

- `threshold_method` selects `"hard"` (the default) or `"mad"`.
- `mad_multiplier` sets the positive multiplier applied to raw MAD (default `3.0`).
- `min_sample_cells_for_mad` sets the minimum sample size for MAD thresholds
  (default `10`).

## Threshold calculation and application

- In MAD mode, thresholds are calculated separately for each sample identified
  by the pipeline's `sample_key`.
- Lower bounds for transcript counts, unique genes, cell area, and (for CosMx)
  DAPI use `median - mad_multiplier * MAD`. Cell area also receives an upper
  bound at `median + mad_multiplier * MAD`; lower bounds are clamped to zero.
  The former `1.4826` scaling factor is not used.
- Samples with fewer than `min_sample_cells_for_mad` cells use configured hard
  thresholds for all metrics. If a metric has no finite values or a zero or
  non-finite MAD, only that metric falls back to its configured hard threshold.
  Both cases are logged as warnings.
- The same thresholds are used for cell filtering, QC pass/fail summaries,
  plots, and the exported `qc_thresholds.json`. The QC metrics CSV includes the
  sample key so each cell can be matched to its sample thresholds.
- Gene-level `min_cells` filtering and normalization behavior are unchanged.

## Tests and documentation

- `tests/unit/test_qc.py` covers the existing hard/global-MAD behavior,
  per-sample thresholds and filtering, and the small-sample hard-threshold
  fallback.
- `docs/modules/1_qc.md` documents the new per-sample behavior and configuration.
- Validation: the targeted test command in the project container,
  `python -m pytest -p no:cacheprovider -q tests/unit/test_qc.py`, completed with
  **7 passed** and three dependency warnings.
