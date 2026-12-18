# Changelog

## manydist 0.5.2

### Dependencies

- Removed unused imports of `distances` and `readr` and dropped unused
  suggested packages. `rsample` and `tune` are now optional. The nearest
  neighbour model registers its tuning method through `generics`.

### Indicator-based dissimilarities

- Corrected `method_cat = "st_dev"` to sum the two inverse indicator
  standard deviations on a mismatch. It no longer duplicates `"cat_dis"`
  after ordinary variable-wise commensuration.

- Restored the per-variable `1/q` factor for `"mca"`, where `q` counts
  observed training levels. This affects raw distances and can affect
  distances with a binding `comm_eps`, but cancels under ordinary
  weighting.

- For custom, Hennig-Liao and unbiased specifications, factors with only
  one observed training level now contribute zero to both training and
  test-to-training distances instead of failing during dummy coding.

- Fixed `method_cat = "mca"` with `commensurable = TRUE`. Training and
  test-to-training distances now retain the category-frequency
  adjustment instead of reducing to simple matching. The optional
  `comm_eps` bound applies to each variable’s frequency-adjusted
  training mean.

### Optional safeguard for small training dissimilarities

- [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  and
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md)
  accept `comm_eps` to bound variable-wise weights by `1 / comm_eps`.
  The default (`NULL`) leaves distances unchanged. The bound uses the
  scale after preprocessing and does not apply to a jointly scaled
  numerical block. Benchmark specifications can also supply a bound per
  row.

### Compact pairwise axes and a single normalized-MAD name

- Benchmark summary tables and heatmaps now omit the structurally empty
  first column as well as the empty final row. The first method remains
  on the row axis, the final method on the column axis, and all pairwise
  values and returned results are retained. Two successful methods
  produce one cell.
- Removed the legacy `mad_normalized` result column and plot-metric
  alias from LOVO diagnostics and LOVO comparisons. Use
  `relative_distance` exclusively. Print and summary methods no longer
  fall back to the old field. This is an intentional interface change;
  the relative-distance calculations are unchanged.

### Consistent optional variant names in LOVO comparisons

- [`compare_lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/compare_lovo_mdist.md)
  now accepts fully named, partly named, and unnamed `methods` lists,
  using the same label generator as
  `all_dist_method_specs(methods = ...)` for benchmarking. Supplied
  nonblank names are preserved, unnamed custom entries receive
  `custom_1`, `custom_2`, etc., and unnamed presets use their preset
  names. Generated labels avoid collisions; duplicate supplied names
  give an informative error.
- These labels are retained in the stored methods, results, summaries,
  and plot legends. LOVO-specific per-method arguments remain supported;
  no distance settings or diagnostic calculations are changed.

### Optional names for explicit benchmark specifications

- `all_dist_method_specs(methods = ...)` now accepts fully named, partly
  named, and unnamed lists. Supplied names remain unchanged; unnamed
  presets use their preset names and unnamed custom entries receive
  compact `custom_1`, `custom_2`, … labels. Missing or blank names are
  treated alike.
- Generated labels avoid collisions with every supplied name and earlier
  generated label. Duplicate supplied names still give an error, and all
  specification/argument validation remains in place. Labels are used
  consistently in benchmark summaries and plots; full settings remain in
  the specification table.

### Compact benchmark displays

- Benchmark [`summary()`](https://rdrr.io/r/base/summary.html) tables
  and `autoplot()` heatmaps now omit the structurally empty final row of
  the upper triangle. The final method remains a column and all pairwise
  comparisons are preserved. This also applies to truncated summary
  displays and faceted clustering heatmaps; `n = 1` explains that at
  least two methods are needed for a pairwise display.
- Fixed benchmark `autoplot()` default-metric selection when no `metric`
  is supplied; it now correctly uses `"relative_distance"`.
- The descriptive footer in `summary(MDist)` now wraps to the console
  width, keeping regular-font manuscript output within the margins
  without changing the diagnostics or returned object.

### Optional MDS benchmark diagnostics

- [`benchmark_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/benchmark_mdist.md)
  now defaults to `mds = FALSE`, consistent with
  [`lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/lovo_mdist.md).
  Set `mds = TRUE` to request MDS congruence and alienation; `dims`
  controls the representation only when MDS is enabled. The new argument
  is appended, preserving the positions of existing arguments.
- Disabled MDS performs no fitting and omits those diagnostics from
  returned comparisons, summaries, and plots. Requesting an unavailable
  MDS metric explains how to enable it. Distance and optional clustering
  diagnostics are unaffected; explicitly supplying `dims` while MDS is
  disabled gives a warning.

### Reuse explicit distance specifications for benchmarking

- `all_dist_method_specs(methods = variants)` converts a named list of
  distance specifications, including lists used for
  [`compare_lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/compare_lovo_mdist.md),
  into a benchmark table. Each element becomes one row, its name
  supplies the display label, omitted custom settings follow
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  defaults, and optional `block_comm` settings are retained. Existing
  grid calls are unchanged.
- Explicit lists are not expanded or deduplicated. Unsupported
  arguments, ambiguous preset/component overrides, and mixed list/grid
  requests give informative errors instead of silently dropping
  settings.

### Relevant print fields only

- `MDist` printing now omits principal-component counts and inertia
  thresholds unless `method_num = "pc_scores"`. A `NULL` inertia
  threshold is always omitted, including when fields are explicitly
  selected with `show`.

### No redundant numerical scaling under commensurability

- [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  now resolves its default `method_num = NULL` to `"none"` when
  `commensurable = TRUE`, and to `"std"` otherwise. Explicit numerical
  methods, including `"pc_scores"`, remain available and are not
  silently replaced.
- `u_indep` and `u_mix` now specify `"none"` instead of `"std"`; the
  redundant scaling step is removed without changing their mathematical
  distances. `euclidean` and `hl` retain their standard-deviation
  scaling, and PCA-based presets are unchanged. The recipe interface
  resolves named presets the same way.
- Commensurable custom grids use `"none"` rather than `"std"` as their
  canonical affine-scaling representative; the grid size is unchanged.
  Explicit range scaling still clips out-of-range new observations, so
  it is not universally equivalent to the other affine choices for test
  data.

### Explicit numerical-block commensurability

- Added `block_comm = FALSE` to
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  and
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md).
  With custom `method_num = "pc_scores"` and `commensurable = TRUE`,
  setting it to `TRUE` whitens the retained PCs and scales their
  complete Manhattan distance as a numerical block, targeting the
  original number of numerical variables. Categorical contributions
  retain variable-wise commensurability, and fitted numerical
  transformations and block weights use training data only.
- `u_dep_bw` enables these same explicit settings; its distances are
  unchanged. Custom benchmark specifications may include an optional
  `block_comm` column. Existing default specification grids and
  componentwise calculations are unchanged.

### Simplified direct kNN prediction

- Removed `dist_fun` from public
  [`knn_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/knn_dist.md).
  Supplying `new_data` selects tabular prediction using
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  internally; `dist_args` passes its distance settings. Without
  `new_data`, `x` contains precomputed test-to-training distances. The
  lower-level tidymodels engine interfaces are unchanged.

### Simpler specification grids

- Removed `mode` from
  [`all_dist_method_specs()`](https://alfonsoiodicede.github.io/manydist_package/reference/all_dist_method_specs.md).
  The default `preset = NULL` returns custom combinations, a vector of
  names returns only those named presets, and `preset = "all"` returns
  all named presets. Include `"custom"` in a preset selection to also
  generate component-filtered custom rows. Component filters without
  custom rows are rejected rather than ignored.
- Commensurable custom grids now retain only `"std"` and `"pc_scores"`,
  omitting `"robust"` as redundant. This changes the candidate grid
  only;
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  still supports all its numerical preprocessing choices.
- Select response-aware specifications using method metadata or explicit
  preset/method names instead of the former `response_aware_only` mode.

### Consistent new-data distances

- Replaced the Euclidean cross-distance backend used by `HLeucl` and
  `hl` with direct coordinate differences. This prevents zero
  test-to-training distances observed with larger training sets in the
  previous backend, for both commensurable and non-commensurable
  `HLeucl`.
- Corrected Gower’s test-to-training average to divide by the number of
  original predictors rather than the number of expanded dummy columns.
  Training-to-training distances and the unaveraged Gower sum are
  unchanged.

### Training-only commensurability

- Corrected numerical and categorical commensurability so each
  contribution uses its training-to-training mean before aggregation,
  never the mean of a test-to-training matrix. This applies to
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  and
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md),
  including indicator-based categorical methods. Existing variable-wise
  training averages (including the zero diagonal) are preserved.
- Numerical absolute-distance means and categorical means are obtained
  without allocating observation-level training squares solely for
  normalization.
- Robust numerical preprocessing now also uses training medians and IQRs
  rather than recomputing them on each test batch.

### Direct prediction

- Added
  [`knn_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/knn_dist.md)
  for direct classification, class probabilities, and regression from
  test-to-training distances, or from tabular predictors using
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  internally. The `response` argument selects and excludes the outcome
  column without manual predictor selection. Existing fit/predict engine
  functions remain available for tidymodels and compatibility.
- Fixed neighbour indexing for a single test observation with multiple
  neighbours and probability output for a single outcome level. Empty
  precomputed test matrices are also supported in the kNN helpers.

### Diagnostics

- Removed the redundant `spec_type` field from distance-specification
  grids and benchmark results. `preset = "custom"` selects explicit
  method settings; named presets select their predefined settings.
  Legacy `spec_type` columns are ignored on input. Update grid filters
  to use `preset` instead.

- Changed LOVO and LOVO-comparison plots so `reorder = TRUE` ranks
  variables within their categorical and numerical groups, preserving
  the meaning of the background bands. Comparison rankings use the mean
  metric across methods; `top_n` selection remains global.

- Changed the default fill gradient for pairwise benchmark heatmaps to
  coral (`#E76F51`) for lower values and blue (`#008CFF`) for higher
  values, with regular-weight white cell labels. This applies to all
  metrics plotted by
  [`autoplot.MDistBenchmark()`](https://alfonsoiodicede.github.io/manydist_package/reference/autoplot.MDistBenchmark.md),
  including clustering agreement.

- Left self-comparison tiles on the main diagonal blank. ARI heatmaps
  now use a fixed 0 to 1 colour scale instead of the observed range.
  Negative ARIs remain labelled and use the low-end colour.

- Changed MDS-based diagnostics in
  [`lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/lovo_mdist.md)
  and
  [`compare_lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/compare_lovo_mdist.md)
  to be opt-in. Set `mds = TRUE` to compute congruence and alienation
  diagnostics; `dims = 2` remains the default MDS dimensionality when
  MDS is requested. Distance-based LOVO diagnostics remain available by
  default, and clustering diagnostics remain controlled by `cluster_k`.

- Added compact [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for
  `MDistBenchmark` objects. The full benchmark remains available as a
  tibble, while interactive output emphasizes run status and failures.
  [`summary()`](https://rdrr.io/r/base/summary.html) displays one
  labelled upper-triangular table per diagnostic, with blank diagonal
  and lower triangle. Use `metric` to select measures (default: all;
  `"ari"` selects all available clustering ARIs), and `digits` to
  control rounding. It still invisibly returns the complete, unrounded
  pairwise-results tibble for further analysis.

- Removed `benchmark_comparisons()`. Use `pairs <- summary(result)`
  instead. This is a breaking API change; `autoplot()` continues to work
  directly on the benchmark object.

### Distance construction

- Added the `"u_dep_bw"` preset for association-aware distances with
  block-wise numerical commensurability. The preset computes Manhattan
  distances on whitened principal-component scores and scales the
  complete numerical block so that its mean over distinct training pairs
  equals the number of original numerical variables. It retains the
  response-aware categorical construction used by `"u_dep"`.

- `"u_dep_bw"` supports principal-component selection through `ncomp` or
  `threshold`. For new observations, the PCA transformation and
  numerical block scaling estimated from the training data are reused.

## manydist 0.5.1

### Benchmarking and diagnostics

- Extended
  [`benchmark_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/benchmark_mdist.md)
  to compare every pair of successful distance specifications using mean
  absolute distance differences, symmetric relative distance,
  multidimensional-scaling congruence, and alienation.
- Added optional clustering comparisons to
  [`benchmark_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/benchmark_mdist.md).
  Supplying `cluster_k` computes pairwise adjusted Rand indices for PAM,
  hierarchical, and/or spectral clustering; clustering is skipped when
  `cluster_k = NULL`.
- Added `benchmark_comparisons()` to extract the pairwise diagnostics
  stored in an `MDistBenchmark` result without recomputing the
  distances.
- Added an `autoplot()` method for `MDistBenchmark` objects, with
  annotated heatmaps for distance, geometry, and clustering-agreement
  diagnostics.

### Distance construction and recipe workflows

- Updated
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md)
  so response-aware specifications can obtain a single outcome directly
  from the recipe formula during preparation. The fitted response-aware
  profiles are reused when new data are baked, so assessment and test
  outcomes are neither required nor used.
- Added the `response_used` argument to
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md),
  allowing response use to be disabled explicitly.
- Allowed `method_num` to override the default standardization of the
  `"euclidean"` preset for numerical-only data. In particular,
  `method_num = "none"` computes ordinary Euclidean distances on the
  original variables.

### Data

- Added `wdi_2022`, a documented snapshot of selected 2022 World
  Development Indicators for reproducible mixed-type distance examples.

### Documentation and testing

- Added focused tests for response-aware
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md)
  workflows and the pairwise benchmarking interface.
- Expanded the package website with task-oriented articles on distance
  construction, diagnostics and benchmarking, clustering, and
  nearest-neighbour workflows.

## manydist 0.5.0

### Major changes

- Expanded `manydist` from a package focused on mixed-type distance
  construction to a broader framework for distance-based learning with
  mixed-type data.
- Updated the package title and description to reflect support for
  distance construction, distance-based modelling workflows,
  variable-importance diagnostics, and clustering.
- Changed the package maintainer from Angelos Markos to Alfonso Iodice
  D’Enza.

### Distance construction

- Added a revised
  [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  interface and documentation for mixed-type distance construction.
- Added support for additional mixed-type distance specifications and
  presets.
- Added response-aware distance construction tools for supervised
  mixed-type workflows.
- Added interaction-aware distance components for continuous-categorical
  relationships.
- Added helper infrastructure for preprocessing and applying mixed-type
  distance specifications consistently across training and new data.
- Added utilities for generating and benchmarking distance-method
  specifications.

### Distance-based learning workflows

- Added
  [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md)
  for integrating `manydist` distances into `recipes` and tidymodels
  workflows.
- Added
  [`nearest_neighbor_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  and related prediction functions for nearest-neighbour models based on
  precomputed or manydist-generated distances.
- Added
  [`pam_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/pam_dist.md)
  for partitioning around medoids using manydist dissimilarities.
- Added
  [`spectral_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/spectral_dist.md)
  and
  [`spectral_from_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/spectral_from_dist.md)
  for spectral clustering from distance matrices.
- Added support functions for converting distances to affinities and
  fitting distance-based clustering models.

### Variable importance and diagnostics

- Added
  [`lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/lovo_mdist.md)
  for leave-one-variable-out diagnostics of distance matrices.
- Added
  [`compare_lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/compare_lovo_mdist.md)
  and
  [`lovo_method_spec()`](https://alfonsoiodicede.github.io/manydist_package/reference/lovo_method_spec.md)
  for comparing LOVO diagnostics across multiple distance
  specifications.
- Added congruence- and alienation-based diagnostics for comparing
  multidimensional scaling configurations.
- Added optional clustering-based LOVO diagnostics using PAM,
  hierarchical clustering, and spectral clustering.

### Data generation and benchmarking

- Added
  [`gen_mixed()`](https://alfonsoiodicede.github.io/manydist_package/reference/gen_mixed.md)
  and
  [`generate_dataset()`](https://alfonsoiodicede.github.io/manydist_package/reference/generate_dataset.md)
  for generating mixed-type example and simulation data.
- Added
  [`benchmark_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/benchmark_mdist.md)
  for benchmarking distance specifications across datasets and method
  grids.
- Added
  [`all_dist_method_specs()`](https://alfonsoiodicede.github.io/manydist_package/reference/all_dist_method_specs.md)
  and distance-method metadata helpers.

### Documentation

- Added documentation for the new modelling, clustering, LOVO,
  benchmarking, and recipe functions.
- Updated the package-level description and metadata for the `0.5.0`
  release.
- Removed CRAN-inappropriate development files, caches, and vignette
  outputs from the source build.
