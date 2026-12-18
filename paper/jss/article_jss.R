# Generated from article.qmd by build_submission.R; do not edit by hand.
# Run Rscript article_jss.R from the extracted submission folder.
# Install the supplied manydist source package and dependencies first.
options(width = 80, useFancyQuotes = FALSE)
.jss_args <- grep('^--file=', commandArgs(FALSE), value = TRUE)
if (length(.jss_args) == 1L) {
  setwd(dirname(normalizePath(sub('^--file=', '', .jss_args))))
}
dir.create('replication-output', showWarnings = FALSE)
grDevices::pdf('replication-output/figures.pdf', width = 7, height = 5)

## -----------------------------------------------------------------------------
#| label: tbl-related-homogeneous
#| tbl-cap: "R packages providing distances or dissimilarities for homogeneous numerical, categorical, or binary data."
#| tbl-colwidths: [35, 65]
#| echo: false

related_software <- readr::read_csv(
  file.path("data", "related-software.csv"),
  show_col_types = FALSE
)

format_related_software <- function(group) {
  output <- related_software |>
    dplyr::filter(.data$group == .env$group) |>
    dplyr::transmute(
      Software = if (knitr::is_latex_output()) {
        paste0(
          "\\pkg{", .data$package, "}\\texttt{::",
          gsub("_", "\\_", .data[["function"]], fixed = TRUE), "()}"
        )
      } else {
        paste0(.data$package, "::", .data[["function"]], "()")
      },
      Description = .data$description |>
        sub("mixed-data distance", "mixed-variable distance", x = _, fixed = TRUE) |>
        sub("Mixed-data clustering", "Clustering of mixed-type data", x = _, fixed = TRUE),
      .citation_key = .data$citation_key
    )

  if (knitr::is_latex_output()) {
    # Michel's review: show all six kmed::distmix() formulations in Table 2.
    output$Description[output$.citation_key == "kmed"] <- paste0(
      "\\textcolor{michelgreen}{Mixed-variable distances: Gower, Podani, ",
      "Wishart, Huang, Harikumar--PV, and Ahmad--Dey.}"
    )

    middle_cell <- function(value, proportion) {
      width <- paste0(
        "(\\linewidth - 2\\tabcolsep) * ",
        "\\real{", proportion, "}"
      )
      paste0(
        "\\multicolumn{1}{>{\\raggedright\\arraybackslash}m{",
        width,
        "}}{",
        value,
        "}"
      )
    }

    software_entries <- paste0(
      "\\shortstack[l]{{\\small ",
      output$Software, "}",
      "\\\\[-2pt]{\\footnotesize \\citep{",
      output$.citation_key,
      "}}}"
    )

    output <- output |>
      dplyr::mutate(
        Software = middle_cell(software_entries, "0.3500"),
        Description = middle_cell(.data$Description, "0.6500"),
        Software = dplyr::if_else(
          dplyr::row_number() == 1L,
          .data$Software,
          paste0("\\hline ", .data$Software)
        )
      )
  } else {
    output <- output |>
      dplyr::mutate(
        Software = paste0(
          .data$Software,
          " [@",
          .data$.citation_key,
          "]"
        )
      )
  }

  output |>
    dplyr::select(-".citation_key")
}

knitr::kable(
  format_related_software("homogeneous")
)


## -----------------------------------------------------------------------------
#| label: tbl-related-mixed
#| tbl-cap: "R packages implementing distances or dissimilarities for mixed numerical and categorical data."
#| tbl-colwidths: [35, 65]
#| echo: false

knitr::kable(
  format_related_software("mixed")
)


## -----------------------------------------------------------------------------
#| label: prepare-penguins-analysis

penguins <- palmerpenguins::penguins |>
  dplyr::select(-year) |>
  tidyr::drop_na()


## -----------------------------------------------------------------------------
#| label: split-penguins-analysis

set.seed(2026)

penguin_split <- rsample::initial_split(penguins, prop = 0.75, 
                                        strata = species)

penguin_train <- rsample::training(penguin_split)
penguin_test <- rsample::testing(penguin_split)


## -----------------------------------------------------------------------------
#| label: build-default-from-components
library("manydist")
d_default <- mdist(
  penguin_train[, -1],
  method_num = "none", method_cat = "tvd", commensurable = TRUE
)


## -----------------------------------------------------------------------------
#| label: build-default-distance

d_default <- mdist(penguin_train[, -1])


## -----------------------------------------------------------------------------
#| label: print-default-distance-object

print(d_default)


## -----------------------------------------------------------------------------
#| label: prepare-default-summary-rng
#| include: false

paper_summary_rng_state <- .Random.seed
set.seed(2026)


## -----------------------------------------------------------------------------
#| label: summarize-default-distance-object

summary(d_default)


## -----------------------------------------------------------------------------
#| label: restore-default-summary-rng
#| include: false

.Random.seed <- paper_summary_rng_state
rm(paper_summary_rng_state)


## -----------------------------------------------------------------------------
#| label: build-gower-sum-from-components

d_gower_sum <- mdist(
  penguin_train[, -1],
  method_num = "range", method_cat = "matching", commensurable = FALSE
)


## -----------------------------------------------------------------------------
#| label: build-u-mix-distance

d_u_mix <- mdist(penguin_train[, -1],preset = "u_mix")



## -----------------------------------------------------------------------------
#| label: build-response-aware-distance

d_response <- mdist(penguin_train,response = species,method_num = "robust", 
                    method_cat = "tvd", commensurable = FALSE)


## -----------------------------------------------------------------------------
#| label: apply-response-distance-new-data

d_response_new <- mdist(
  penguin_train,
  response = species,
  method_num = "robust", 
  method_cat = "tvd", commensurable = FALSE,
  new_data = penguin_test[, -1]
)


## -----------------------------------------------------------------------------
#| label: diagnose-gower-distance

lovo_gower <- lovo_mdist(
  penguin_train[ , -1],
  preset = "gower"
)


## -----------------------------------------------------------------------------
#| label: fig-gower-lovo
#| fig-cap: "Relative leave-one-variable-out contributions under Gower distance. Larger values indicate a larger relative change in the pairwise dissimilarities when the variable is omitted."
#| fig-width: 6
#| fig-height: 3.2

ggplot2::autoplot(lovo_gower)


## -----------------------------------------------------------------------------
#| label: inspect-gower-distance-diagnostics

lovo_gower$results 


## -----------------------------------------------------------------------------
lovo_gower <- lovo_mdist(
  penguin_train[,-1],
  preset = "gower",
  mds = TRUE,
  cluster_methods = c("hclust", "pam", "spectral"),
  cluster_k = 3
)


## -----------------------------------------------------------------------------
#| label: plot-gower-lovo-downstream

a <- ggplot2::autoplot(
  lovo_gower,
  metric = "ac_importance"
)

b <- ggplot2::autoplot(
  lovo_gower,
  metric = "hclust_importance"
)


## -----------------------------------------------------------------------------
#| label: style-gower-lovo-downstream
#| include: FALSE
#| echo: FALSE

variable_labels <- c(
  island = "Island", sex = "Sex",
  bill_length_mm = "Bill\nlength",
  bill_depth_mm = "Bill\ndepth",
  flipper_length_mm = "Flipper\nlength",
  body_mass_g = "Body\nmass"
)

a <- a + ggplot2::labs(
  title = "(a) MDS configuration", y = "Alienation coefficient", x = NULL
)
b <- b + ggplot2::labs(
  title = "(b) Hierarchical clustering", y = "1 - ARI", x = NULL
)

lovo_plot_style <- list(
  ggplot2::scale_x_discrete(labels = variable_labels),
  ggplot2::scale_y_continuous(limits = c(0, NA)),
  ggplot2::theme(
    legend.position = "none",
    plot.title = ggplot2::element_text(size = 10, face = "plain"),
    axis.title = ggplot2::element_text(size = 9),
    axis.text = ggplot2::element_text(size = 8),
    axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
    panel.grid.minor = ggplot2::element_blank()
  )
)
a <- a + lovo_plot_style
b <- b + lovo_plot_style



## -----------------------------------------------------------------------------
#| label: fig-gower-lovo-downstream
#| fig-cap: "Downstream leave-one-variable-out diagnostics under Gower distance for the penguin training data. (a) Alienation coefficient comparing the two-dimensional classical MDS configurations before and after omitting each variable. (b) One minus the adjusted Rand index (ARI) comparing the full and reduced complete-linkage hierarchical clustering partitions, each with three clusters."
#| fig-width: 6.5
#| fig-height: 3.2

patchwork::wrap_plots(a, b, nrow = 1)



## -----------------------------------------------------------------------------
variants <- list(
  Gower = list(preset = "gower"),
  Euclidean = list(preset = "euclidean"),
  HL = list(preset = "hl"),
  `Unbiased Gower` = list(
    method_num = "range",
    method_cat = "matching",
    commensurable = TRUE
  )
)

lovo_comparison <- compare_lovo_mdist(
  penguin_train[ , -1],
  methods = variants,
  cluster_methods = "pam",
  cluster_k = 3
)


## -----------------------------------------------------------------------------
#| label: fig-compare-lovo-distance
#| fig-cap: "Relative leave-one-variable-out contributions under four distance specifications."
#| fig-width: 6.3
#| fig-height: 3.6

ggplot2::autoplot(lovo_comparison)


## -----------------------------------------------------------------------------
#| label: fig-compare-lovo-pam
#| fig-cap: "Leave-one-variable-out importance (1 - ARI) for three-cluster PAM solutions under four distance specifications."
#| fig-width: 6.3
#| fig-height: 3.6

ggplot2::autoplot(
  lovo_comparison,
  metric = "pam_importance"
)


## -----------------------------------------------------------------------------
#| label: benchmark-candidate-distances

benchmark_variants <- list(
  `My distance` = list(
    method_cat = "eskin", method_num = "none", commensurable = TRUE
  ),
  list(
    method_cat = "matching", method_num = "robust", commensurable = FALSE
  ),
  list(preset = "gower")
)

candidate_specs <- all_dist_method_specs(methods = benchmark_variants)
candidate_specs


## -----------------------------------------------------------------------------
#| label: run-candidate-benchmark

set.seed(2026)

distance_benchmark <- benchmark_mdist(
  penguin_train[,-1],
  specs = candidate_specs,
  mds = TRUE,
  cluster_k = 3,
  cluster_methods = "pam"
)


## -----------------------------------------------------------------------------
pairwise_results <- summary(distance_benchmark, metric = "ari_pam")


## -----------------------------------------------------------------------------
#| label: fig-benchmark-relative-distance
#| fig-cap: "Pairwise symmetric relative distances among three candidate distance specifications. Smaller values indicate closer numerical agreement relative to the overall magnitudes of the dissimilarities; differences in scale between candidates still contribute to this measure."
#| fig-width: 5.5
#| fig-height: 4.2

ggplot2::autoplot(
  distance_benchmark,
  metric = "relative_distance"
)


## -----------------------------------------------------------------------------
#| label: predict-penguin-knn-tabular

data_preds <- knn_dist(
  x = penguin_train,
  response = "species",
  new_data = penguin_test,
  k = 5,
  dist_args = list(preset = "gower"),
  type = "class"
)


## -----------------------------------------------------------------------------
#| label: compute-penguin-knn-distances

d_knn_test <- mdist(
  penguin_train[,-1],
  new_data = penguin_test[,-1],
  preset = "gower"
)

distance_preds <- knn_dist(
  x = d_knn_test$distance,
  y = penguin_train$species,
  k = 5,
  type = "class"
)


## -----------------------------------------------------------------------------
#| label: build-penguin-knn-workflow

penguin_recipe <- recipes::recipe(
  species ~ .,
  data = penguin_train
) |>
  step_mdist(
    recipes::all_predictors(),
    preset = "gower",
    output = "distance_to_training"
  )


## -----------------------------------------------------------------------------
#| label: specify-penguin-knn-model

penguin_knn_spec <- manydist::nearest_neighbor_dist(
  mode = "classification",
  neighbors = 5
) |>
  parsnip::set_engine("manydist")


## -----------------------------------------------------------------------------
#| label: assemble-penguin-knn-workflow

penguin_workflow <- workflows::workflow() |>
  workflows::add_recipe(penguin_recipe) |>
  workflows::add_model(penguin_knn_spec)


## -----------------------------------------------------------------------------
#| label: fit-penguin-knn-workflow

penguin_workflow_fit <- workflows::fit(
  penguin_workflow,
  data = penguin_train
)


## -----------------------------------------------------------------------------
#| label: predict-penguin-knn-workflow

workflow_preds <- stats::predict(
  penguin_workflow_fit,
  new_data = dplyr::select(penguin_test, -species)
)


## -----------------------------------------------------------------------------
#| label: compare-penguin-knn-workflow

c(
  all.equal(data_preds, distance_preds),
  all.equal(data_preds, workflow_preds$.pred_class)
)


## -----------------------------------------------------------------------------
#| label: prepare-wdi-data

utils::data("wdi_2022", package = "manydist")
wdi_clustering <- wdi_2022 |>
  dplyr::select(-country)


## -----------------------------------------------------------------------------
#| label: define-wdi-presets

distance_presets <- c(
  gower = "gower", euclidean = "euclidean",
  u_indep = "u_indep", u_dep = "u_dep", u_mix = "u_mix"
)


## -----------------------------------------------------------------------------
#| label: prepare-wdi-labels
#| echo: false

distance_labels <- c(
  gower = "Gower",
  euclidean = "Euclidean",
  u_indep = "Unbiased independent",
  u_dep = "Unbiased dependent",
  u_mix = "Unbiased mixed"
)


## -----------------------------------------------------------------------------
#| label: build-wdi-clustering-recipes

clustering_recipes <- purrr::map(
  distance_presets,
  ~ recipes::recipe(~ ., data = wdi_clustering) |>
    step_mdist(
      recipes::all_predictors(),
      preset = .x,
      output = "pairwise"
    )
)


## -----------------------------------------------------------------------------
#| label: fit-wdi-clustering-grid

avg_sil <- function(fit) {
  mean(cluster::silhouette(
    fit$clusters, stats::as.dist(fit$train_matrix)
  )[, "sil_width"])
}

set.seed(2026)
clustering_summary <- purrr::map(clustering_recipes, function(rec) {
  pam <- generics::fit(pam_dist(4),
                       recipe = rec, data = wdi_clustering)
  sp <- generics::fit(spectral_dist(4, nstart = 50),
                      recipe = rec, data = wdi_clustering)

  tibble::tibble(
    PAM = avg_sil(pam),
    Spectral = avg_sil(sp),
    ARI = aricode::ARI(pam$clusters, sp$clusters)
  )
}) |>
  purrr::list_rbind(names_to = "distance")


## -----------------------------------------------------------------------------
#| label: tbl-wdi-clustering-summary
#| tbl-cap: "Four-cluster WDI solutions under five distances and two clustering methods."
#| echo: false

knitr::kable(
  clustering_summary |>
    dplyr::transmute(
      Distance = unname(distance_labels[distance]),
      `PAM silhouette` = PAM,
      `Spectral silhouette` = Spectral,
      `PAM--spectral ARI` = ARI
    ),
  digits = 3
)


## -----------------------------------------------------------------------------
#| label: specs-wdi-clustering-ari

specs <- all_dist_method_specs(preset = distance_presets) |>
  dplyr::arrange(match(preset, distance_presets))


## -----------------------------------------------------------------------------
#| label: label-wdi-clustering-ari
#| include: false

specs$label <- unname(distance_labels[specs$preset])


## -----------------------------------------------------------------------------
#| label: benchmark-wdi-clustering-ari

set.seed(2026)

bench <- benchmark_mdist(
  wdi_clustering,
  specs = specs,
  cluster_k = 4,
  cluster_methods = c("pam", "spectral"),
  spectral_nstart = 50
)




## -----------------------------------------------------------------------------
#| label: fig-wdi-clustering-ari
#| fig-cap: "Pairwise adjusted Rand indices for four-cluster WDI partitions. Within each panel, the clustering method is held fixed while the distance varies. Self-comparisons are omitted; colours use a fixed ARI scale from 0 to 1."
#| fig-width: 6.5
#| fig-height: 4.8
#| fig-pos: "H"
#| echo: false

ggplot2::autoplot(bench, metric = "ari") +
  ggplot2::labs(fill = "ARI") +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold")
  )


## -----------------------------------------------------------------------------
#| label: prepare-wdi-classification

utils::data("wdi_2022", package = "manydist")
wdi_classification <- wdi_2022 |>
  dplyr::filter(income != "Not classified") |>
  dplyr::mutate(
    income = forcats::fct_drop(income),
    region = forcats::fct_collapse(
      region,
      Americas = c("North America", "Latin America & Caribbean")
    )
  ) |>
  dplyr::select(-country, -lending)


## -----------------------------------------------------------------------------
#| label: split-wdi-classification

set.seed(2026)
wdi_split <- rsample::initial_split(
  wdi_classification,
  prop = 0.75,
  strata = income
)

wdi_train <- rsample::training(wdi_split)


## -----------------------------------------------------------------------------
#| label: resample-wdi-classification

set.seed(2026)
wdi_folds <- rsample::vfold_cv(
  wdi_train,
  v = 5,
  strata = income
)


## -----------------------------------------------------------------------------
#| label: prepare-neighbor-grid

distance_presets <- c(
  gower = "gower", euclidean = "euclidean",
  u_indep = "u_indep", u_dep = "u_dep", u_mix = "u_mix"
)

neighbor_grid <- tibble::tibble(
  neighbors = c(1L, 3L, 5L, 7L, 9L, 15L)
)


## -----------------------------------------------------------------------------
#| label: prepare-income-labels
#| echo: false

distance_labels <- c(
  gower = "Gower",
  euclidean = "Euclidean",
  u_indep = "Unbiased independent",
  u_dep = "Unbiased dependent",
  u_mix = "Unbiased mixed"
)


## -----------------------------------------------------------------------------
#| label: build-wdi-classification-workflows

classification_recipes <- purrr::map(
  distance_presets,
  ~ recipes::recipe(income ~ ., data = wdi_train) |>
    step_mdist(
      recipes::all_predictors(),
      preset = .x,
      output = "distance_to_training"
    )
)



## -----------------------------------------------------------------------------
#| label: specify-wdi-classification-model

knn_spec <- nearest_neighbor_dist(
  mode = "classification",
  neighbors = tune::tune()
) |>
  parsnip::set_engine("manydist")



## -----------------------------------------------------------------------------
#| label: assemble-wdi-classification-workflows

classification_workflows <- workflowsets::workflow_set(
  preproc = classification_recipes,
  models = list(knn = knn_spec)
)


## -----------------------------------------------------------------------------
#| label: tune-wdi-classification-workflows

set.seed(2026)

classification_results <- workflowsets::workflow_map(
  classification_workflows,
  fn = "tune_grid",
  seed = 2026,
  resamples = wdi_folds,
  grid = neighbor_grid,
  metrics = yardstick::metric_set(
    yardstick::bal_accuracy,
    yardstick::accuracy
  ),
  control = tune::control_grid(save_pred = TRUE),
  verbose = FALSE
)


## -----------------------------------------------------------------------------
#| label: rank-wdi-classification-workflows

classification_ranking <- workflowsets::rank_results(
  classification_results,
  rank_metric = "bal_accuracy",
  select_best = TRUE
)


## -----------------------------------------------------------------------------
#| label: collect-wdi-classification-metrics

classification_metrics <- purrr::map_dfr(
  classification_results$wflow_id,
  function(wflow_id) {
    workflowsets::extract_workflow_set_result(
      classification_results,
      wflow_id
    ) |>
      tune::collect_metrics() |>
      dplyr::mutate(wflow_id = wflow_id)
  }
)


## -----------------------------------------------------------------------------
#| label: summarize-wdi-classification-workflows

configurations <- classification_metrics |>
  dplyr::distinct(wflow_id, .config, neighbors)

classification_summary <- classification_ranking |>
  dplyr::filter(.metric == "bal_accuracy") |>
  dplyr::select(wflow_id, .config, mean, std_err, rank) |>
  dplyr::left_join(configurations, by = c("wflow_id", ".config")) |>
  dplyr::arrange(rank)


## -----------------------------------------------------------------------------
#| label: label-wdi-classification-workflows
#| include: false

classification_summary <- classification_summary |>
  dplyr::mutate(
    distance = sub("_knn$", "", wflow_id),
    distance_label = unname(distance_labels[distance])
  )


## -----------------------------------------------------------------------------
#| label: tbl-wdi-classification-ranking
#| tbl-cap: "Best nearest-neighbour configuration for each WDI distance, ranked by five-fold cross-validated balanced accuracy."
#| echo: false

knitr::kable(
  classification_summary |>
    dplyr::transmute(
      Distance = distance_label,
      Neighbours = neighbors,
      `Balanced accuracy` = mean,
      `Standard error` = std_err,
      Rank = rank
    ),
  digits = 3
)


## -----------------------------------------------------------------------------
#| label: paired-wdi-balanced-accuracy
#| include: false

paired_choices <- classification_summary |>
  dplyr::filter(distance %in% c("u_mix", "gower")) |>
  dplyr::select(distance, wflow_id, .config)
paired_wdi <- purrr::pmap_dfr(paired_choices, function(distance, wflow_id, .config) {
  workflowsets::extract_workflow_set_result(classification_results, wflow_id) |>
    tune::collect_metrics(summarize = FALSE) |>
    dplyr::filter(.metric == "bal_accuracy", .data$.config == .env$.config) |>
    dplyr::transmute(id, distance = .env$distance, .estimate)
}) |>
  tidyr::pivot_wider(names_from = distance, values_from = .estimate) |>
  dplyr::arrange(id) |>
  dplyr::mutate(difference = u_mix - gower)
stopifnot(nrow(paired_wdi) == nrow(wdi_folds), !anyNA(paired_wdi$difference))


## -----------------------------------------------------------------------------
#| label: plot-wdi-knn-tuning

profiles <- classification_metrics |>
  dplyr::filter(.metric == "bal_accuracy") |>
  dplyr::mutate(distance = sub("_knn$", "", wflow_id))

tuning_plot <- ggplot2::ggplot(
  profiles, ggplot2::aes(neighbors, mean, colour = distance)
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = mean - std_err, ymax = mean + std_err,
                 fill = distance),
    alpha = 0.09, colour = NA, show.legend = FALSE
  ) +
  ggplot2::geom_line(ggplot2::aes(linetype = distance), linewidth = 0.6) +
  ggplot2::geom_point(size = 1.8)




## -----------------------------------------------------------------------------
#| label: fig-wdi-knn-tuning
#| fig-cap: "Five-fold cross-validated balanced accuracy for WDI income classification. Each curve represents a distance specification; ribbons show plus or minus one standard error."
#| fig-width: 6.4
#| fig-height: 3.7
#| fig-pos: "H"
#| echo: false

tuning_plot +
  ggplot2::scale_x_continuous(
    breaks = neighbor_grid$neighbors
  ) +
  ggplot2::scale_color_brewer(
    labels = distance_labels, palette = "Dark2",
    name = "Distance"
  ) +
  ggplot2::scale_fill_brewer(
    labels = distance_labels, palette = "Dark2"
  ) +
  ggplot2::scale_linetype_manual(
    labels = distance_labels,
    values = c(
      "euclidean" = "22",
      "gower" = "42",
      "u_dep" = "solid",
      "u_indep" = "solid",
      "u_mix" = "solid"
    ),
    name = "Distance"
  ) +
  ggplot2::labs(
    x = "Number of neighbours",
    y = "Cross-validated balanced accuracy"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::guides(
    color = ggplot2::guide_legend(nrow = 2, byrow = TRUE),
    linetype = ggplot2::guide_legend(nrow = 2, byrow = TRUE)
  ) +
  ggplot2::theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: identify-wdi-selection
#| include: false

selected_config <- dplyr::filter(classification_summary, rank == 1L)


## -----------------------------------------------------------------------------
#| label: finalize-wdi-classification-workflow

selected_workflow_id <- classification_ranking |>
  dplyr::filter(.metric == "bal_accuracy") |>
  dplyr::slice_min(
    rank,
    n = 1,
    with_ties = FALSE
  ) |>
  dplyr::pull(wflow_id)

selected_results <- workflowsets::extract_workflow_set_result(
  classification_results,
  selected_workflow_id
)

best_neighbors <- tune::select_best(
  selected_results,
  metric = "bal_accuracy"
)



## -----------------------------------------------------------------------------
#| label: finalize-selected-wdi-workflow

final_wdi_workflow <- workflowsets::extract_workflow(
  classification_results,
  selected_workflow_id
) |>
  tune::finalize_workflow(best_neighbors)



## -----------------------------------------------------------------------------
#| label: evaluate-selected-wdi-workflow

final_wdi_results <- tune::last_fit(
  final_wdi_workflow,
  split = wdi_split,
  metrics = yardstick::metric_set(
    yardstick::bal_accuracy,
    yardstick::accuracy
  )
)

final_wdi_metrics <- tune::collect_metrics(final_wdi_results)


## -----------------------------------------------------------------------------
#| label: inspect-wdi-classification-predictions

wdi_test_predictions <- tune::collect_predictions(
  final_wdi_results
)

wdi_confusion <- yardstick::conf_mat(
  wdi_test_predictions,
  truth = income,
  estimate = .pred_class
)


## -----------------------------------------------------------------------------
#| label: print-final-wdi-classification-metrics
#| echo: false

final_wdi_metrics


## -----------------------------------------------------------------------------
#| label: summarize-final-wdi-classification
#| echo: false

stopifnot(
  identical(selected_config$wflow_id, selected_workflow_id),
  selected_config$neighbors == best_neighbors$neighbors
)

heldout_balanced_accuracy <- final_wdi_metrics |>
  dplyr::filter(.metric == "bal_accuracy") |>
  dplyr::pull(.estimate)

heldout_accuracy <- final_wdi_metrics |>
  dplyr::filter(.metric == "accuracy") |>
  dplyr::pull(.estimate)


## -----------------------------------------------------------------------------
#| label: tbl-wdi-confusion
#| tbl-cap: "Test-set WDI income-group confusion matrix. Rows are predicted classes and columns are observed classes."
#| echo: false

income_abbreviations <- c(
  "High income" = "High",
  "Low income" = "Low",
  "Lower middle income" = "Lower middle",
  "Upper middle income" = "Upper middle"
)

confusion_table <- wdi_confusion$table |>
  as.data.frame() |>
  tibble::as_tibble() |>
  dplyr::mutate(
    Prediction = dplyr::recode(
      as.character(Prediction),
      !!!income_abbreviations
    ),
    Truth = dplyr::recode(
      as.character(Truth),
      !!!income_abbreviations
    )
  ) |>
  tidyr::pivot_wider(
    names_from = Truth,
    values_from = Freq
  )

knitr::kable(confusion_table)


# Checks and machine-readable outputs for the main learning examples.
stopifnot(isTRUE(all.equal(data_preds, distance_preds)))
stopifnot(isTRUE(all.equal(data_preds, workflow_preds$.pred_class)))
utils::write.csv(classification_summary,
  'replication-output/classification-summary.csv', row.names = FALSE)
utils::write.csv(paired_wdi,
  'replication-output/paired-wdi-folds.csv', row.names = FALSE)
utils::write.csv(final_wdi_metrics,
  'replication-output/test-metrics.csv', row.names = FALSE)
utils::write.csv(confusion_table,
  'replication-output/confusion-table.csv', row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()),
  'replication-output/session-info.txt')
grDevices::dev.off()
