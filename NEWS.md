# looOmics 0.99.5

- Require R >= 4.6.0 to match Bioconductor devel.
- In the shift table (`shifts()`), the columns `beta` and `se` are renamed
  `beta_full` (full-sample estimate) and `se_loo` (standard error of the
  leave-one-out refit) so that `std_shift = delta / se_loo` is unambiguous;
  every column of `shifts()` is now documented in `?LOOResult-accessors`.
  `coef()` is unchanged and still reports the full-sample `beta` and `se`.
  
# looOmics 0.99.4

Changes made in response to the Bioconductor package review.

## Breaking changes

- `SummarizedExperiment` (including `TreeSummarizedExperiment`) is now the
  only input class. The `OmicsInput` class, `as_omics_input()` and the
  matrix/data.frame/ExpressionSet/phyloseq adapters were removed. Convert with
  `SummarizedExperiment()`, `as(eset, "SummarizedExperiment")` or
  `mia::convertFromPhyloseq()`. `loo_sensitivity()` now takes `assay_name`,
  `transform` and `pseudocount` directly and performs the input checks.
- `engine = "auto"` was removed; the default engine is `"lm"`.
- The shift-table column `dfbetas` is renamed `std_shift` and the influence
  score `max_dfbetas` is renamed `max_std_shift` (`max_abs_shift` in
  `influence_by_term()` is now `max_std_shift`). The quantity is the
  deletion-based standardized shift `(beta - beta_(i)) / se_(i)`, which is not
  classical DFBETAS; documentation corrected.
- Pooled influence scores, flags, the per-term table and `summary()` now
  exclude the intercept for all engines by default; choose terms with the new
  `terms` argument.
- The unused `block` argument was removed from `run_engine()` and engines;
  supplying `block` to `loo_sensitivity()` is now an error. `run_engine()` now
  takes an `engine` argument and dispatches on `SummarizedExperiment`.

## New features

- Accessors `flags()`, `shifts()`, `influenceScores()`, `failures()`
  (returning `DataFrame`s) and `addInfluence()` to attach per-sample influence
  to `colData`.
- `voom` engine; `unregister_engine()` and `list_engines()`;
  `simulate_loo_data()` for examples.
- `shift_cutoff` argument for `n_features_shifted`; `cooksCutoff` argument
  for the DESeq2 engine.
- `autoplot()` plots the metric used for flagging and forwards `...` to the
  ggplot2 layer.
- Vignette: installation section, real-data examples (airway with DESeq2,
  GlobalPatterns with TreeSummarizedExperiment), limitations, and expanded
  comparison with existing Bioconductor tools.

## Bug fixes

- Missing values in model variables, or variables absent from `colData`, now
  give an informative error instead of a design/assay mismatch.
- DESeq2 engine defaults to `cooksCutoff = FALSE` so outlier genes keep their
  p-values; interaction-design limitation documented.
- `n_features_shifted` no longer counts an `NA` feature when shifts are `NA`.
- `diagnostics$runtime` now stores elapsed seconds (timestamp in
  `diagnostics$timestamp`).
- `LOOResult` validity compares full dimensions of `loo_betas` and `loo_se`.
- Removed the local `%||%`, all uses of `suppressWarnings()`, and the
  redundant `requireNamespace()` check for SummarizedExperiment.
- NAMESPACE and man pages are generated with roxygen2; `Meta/`, `doc/` and
  other build artifacts removed from the repository.

## Packaging

- `DESCRIPTION`: added the author's ORCID iD, added the biocViews `Software`,
  `Regression`, `Sequencing`, `Transcriptomics` and `GeneExpression`, raised
  the R requirement to `R (>= 4.4.0)`, and updated the description and
  dependencies (`Biobase` and `phyloseq` removed; `S4Vectors`, `generics`,
  `mia`, `TreeSummarizedExperiment` and `airway` added).
- `LICENSE`: copyright holder set back to the author's name.
- Added `.gitignore` and `.Rbuildignore`. The `Meta/` and `doc/` build
  artifacts, present in the repository up to 0.99.3, were removed.

# looOmics 0.99.3

- Added a `show()` method for the `OmicsInput` class, printing a compact
  summary of the assay dimensions, feature and sample metadata columns,
  engine, transform, source class and model formula, together with its help
  page. (The class was removed again in 0.99.4.)

# looOmics 0.99.2

- Documented the `i` and `withDimnames` arguments of the `assay()` method for
  `OmicsInput`, which were missing from its help page.
- Removed the duplicated `coef,LOOResult-method` alias from
  `LOOResult-methods.Rd`; the alias is documented in its own help page.

# looOmics 0.99.1

- Added `URL` and `BugReports` fields to `DESCRIPTION`.
- Changed the copyright holder in `LICENSE` from the author's name to
  "looOmics authors" (restored to the author's name in 0.99.4).
- Removed the stray `looOmics.BiocCheck` output folder from the repository.

# looOmics 0.99.0

Bioconductor pre-submission development version.

## New features

- `loo_sensitivity()`: sample-wise leave-one-out revalidation of omics
  differential models with coefficient-shift tracking (delta, standardized
  deletion shifts, significance flips, and within-term feature-rank changes).
- `flag_influential()`: threshold / MAD / top-k / quantile flagging rules.
- `profile_flags()`: univariate (Fisher / chi-square / Wilcoxon) and
  multivariable (logistic regression, ORs) profiling of biological and
  technical sample metadata, including variables in the original model;
  BH adjustment, expected-count-based test selection, deterministic simulated
  Fisher tests, missing-data handling, rare-level collapsing, and separation
  and small-sample safeguards.
- `influence_by_term()`: per-term influence summaries.
- Engines: `lm`, `glm` (family-aware inference), `limma`, `deseq2`
  (formula-driven, raw counts, per-fit size-factor and dispersion
  re-estimation), plus `register_engine()` for custom engines.
- Input adapters: matrix/data.frame always; SummarizedExperiment,
  ExpressionSet, phyloseq when installed. `engine = "auto"` resolves
  deterministically to lm, independent of optional package availability.
- `future`-based parallel execution; results identical across plans under
  the same seed. Fail-soft per-sample error capture.
- Single pseudocount mechanism for log2/CLR transforms.

## Bug fixes (pre-release review)

- CLR transform: corrected column orientation; each sample (column) is now
  centered across features, preserving the features x samples layout.
- Pseudocount: applied exactly once (inside `apply_transform()`); adapters
  no longer add their own.
- Engine selection: `auto` now resolves deterministically to lm instead of
  choosing an engine based on installed optional packages; count-based RNA-seq
  and normalized expression workflows must select DESeq2 or limma explicitly.
- DESeq2 engine: redesigned around the stored model formula and raw integer
  counts instead of the design matrix; transformed, fractional, negative, or
  non-finite inputs are rejected rather than rounded; size factors and
  dispersions are re-estimated for every full and leave-one-out fit.
- Feature ranks: added full-data and leave-one-out ranks within each model
  term, with positive rank changes indicating a weaker numerical rank after
  sample deletion.
- Metadata profiling: original model variables are inferred from the formula,
  retained in the default profile, and labeled as in-model; simulated Fisher
  tests use a reproducible local seed without changing the caller RNG state.
- glm engine: family-aware dispersion (estimated for gaussian/quasi,
  fixed at 1 for binomial/poisson) and inference (t-based vs z-based).
- Metadata profiling: expected-count-based Fisher selection, reproducible
  simulated Fisher tests, NA handling, dropped-covariate reporting with
  reasons, retention and labeling of original model covariates, and
  separation and small-sample safeguards for the adjusted model.
- `n_features_shifted` counts unique features rather than feature-term
  combinations.