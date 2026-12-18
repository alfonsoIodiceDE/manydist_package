# Package index

## Distance construction

- [`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
  : Mixed-type dissimilarities for distance-based learning
- [`dist_methods_tbl()`](https://alfonsoiodicede.github.io/manydist_package/reference/dist_methods_tbl.md)
  : List available \`manydist\` methods
- [`dist_methods_tbl_cat()`](https://alfonsoiodicede.github.io/manydist_package/reference/dist_methods_tbl_cat.md)
  : List available categorical dissimilarities
- [`response_aware_methods()`](https://alfonsoiodicede.github.io/manydist_package/reference/response_aware_methods.md)
  : List response-aware methods
- [`all_dist_method_specs()`](https://alfonsoiodicede.github.io/manydist_package/reference/all_dist_method_specs.md)
  : Create a grid or table of \`mdist()\` method specifications

## Diagnostics and benchmarking

- [`lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/lovo_mdist.md)
  : Leave-one-variable-out diagnostics for distance-based variable
  importance
- [`compare_lovo_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/compare_lovo_mdist.md)
  : Compare LOVO diagnostics across multiple distance specifications
- [`lovo_method_spec()`](https://alfonsoiodicede.github.io/manydist_package/reference/lovo_method_spec.md)
  : Create a LOVO method specification for \`compare_lovo_mdist()\`
- [`benchmark_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/benchmark_mdist.md)
  : Benchmark and compare multiple \`mdist()\` specifications
- [`summary(`*`<MDistBenchmark>`*`)`](https://alfonsoiodicede.github.io/manydist_package/reference/summary.MDistBenchmark.md)
  : Summarize a distance benchmark
- [`autoplot(`*`<MDistBenchmark>`*`)`](https://alfonsoiodicede.github.io/manydist_package/reference/autoplot.MDistBenchmark.md)
  : Plot pairwise distance benchmark comparisons
- [`congruence_coeff()`](https://alfonsoiodicede.github.io/manydist_package/reference/congruence_coeff.md)
  : Congruence coefficient between two configurations

## Prediction and workflows

- [`knn_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/knn_dist.md)
  : Direct nearest-neighbour prediction
- [`fit_knn_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  [`predict_knn_dist_class()`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  [`predict_knn_dist_prob()`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  [`predict_knn_dist_reg()`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  [`nearest_neighbor_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  [`tunable(`*`<nearest_neighbor_dist>`*`)`](https://alfonsoiodicede.github.io/manydist_package/reference/nearest_neighbor_dist.md)
  : Distance-based nearest-neighbour model
- [`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md)
  : Add manydist dissimilarities to a recipe
- [`make_mdist_recipe()`](https://alfonsoiodicede.github.io/manydist_package/reference/make_mdist_recipe.md)
  : Build a recipe that computes mdist-based distance features

## Clustering

- [`pam_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/pam_dist.md)
  : PAM clustering specification based on manydist dissimilarities
- [`spectral_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/spectral_dist.md)
  : Spectral clustering specification based on manydist dissimilarities
- [`spectral_from_dist()`](https://alfonsoiodicede.github.io/manydist_package/reference/spectral_from_dist.md)
  : Spectral clustering from a distance matrix

## Data and simulation

- [`wdi_2022`](https://alfonsoiodicede.github.io/manydist_package/reference/wdi_2022.md)
  : Selected World Development Indicators for 2022
- [`fifa_nl`](https://alfonsoiodicede.github.io/manydist_package/reference/fifa_nl.md)
  : FIFA 21 Player Data - Dutch League
- [`gen_mixed()`](https://alfonsoiodicede.github.io/manydist_package/reference/gen_mixed.md)
  : Generate mixed-type clustering data with signal and noise
- [`generate_dataset()`](https://alfonsoiodicede.github.io/manydist_package/reference/generate_dataset.md)
  : generate toy mixed datasets for the supplementary material: figures
  1 to 3
