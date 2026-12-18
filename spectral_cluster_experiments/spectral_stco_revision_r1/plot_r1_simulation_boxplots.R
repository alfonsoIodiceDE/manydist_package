# Run with Rscript plot_r1_simulation_boxplots.R <saved-run-directory> <figure-directory> [1|2|3].
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L) || !all(dir.exists(args[1:2])) ||
    (length(args) == 3L && !args[3] %in% c("1", "2", "3"))) {
  stop("Supply the saved-run directory, an existing figure directory, and optionally 1, 2, or 3.")
}
simulations <- if (length(args) == 3L) as.integer(args[3]) else 1:3
experiments <- paste0("Simulation_", simulations)

method_ids <- c(
  "Gated_active_average_SC", "Package_no_interaction_SC", "Gower_SC",
  "Modified_Gower_SC", "Euclidean_onehot_SC", "Ahmad_Dey_SC"
)
method_labels <- expression(
  bold(D)[plain(mint)], bold(D)[m], "Gower", atop("Mod.", "Gow."),
  atop("Eucl.", "OH"), "A.-D."
)
method_colours <- setNames(
  c("#71AED1", "#E69A67", "#91C9B3", "#B5A0CF", "#EBCB72", "#B4BBC3"),
  method_ids
)

pattern <- sprintf("^Simulation_[%s]__.*\\.rds$", paste0(simulations, collapse = ""))
files <- list.files(args[1], pattern, full.names = TRUE)
if (!length(files)) stop("No replicate files were found for the selected simulations.")
results <- do.call(rbind, lapply(files, function(file) readRDS(file)$results))
primary <- subset(results, abs(bandwidth_multiplier - 1) < 1e-12)

design_1 <- expand.grid(
  condition = c("reference", "numeric_medium", "numeric_high",
                "categorical_high", "joint_high"),
  state = c("signal", "null"),
  stringsAsFactors = FALSE
)
design_1$experiment <- "Simulation_1"
design_2 <- data.frame(
  condition = c("n500", "n1000"), state = "interaction",
  experiment = "Simulation_2"
)
design_3 <- expand.grid(
  condition = c("npg120_profile0.20", "npg120_profile0.35",
                "npg120_profile0.50", "npg240_profile0.35"),
  state = c("aligned", "decoupled"),
  stringsAsFactors = FALSE
)
design_3$experiment <- "Simulation_3"
design <- subset(rbind(design_1, design_2, design_3), experiment %in% experiments)
expected <- merge(design, expand.grid(method = method_ids, replicate = seq_len(20L)))
key_columns <- c("experiment", "condition", "state", "method", "replicate")
if (nrow(primary) != nrow(expected) ||
    anyDuplicated(primary[key_columns]) ||
    nrow(merge(primary, expected, by = key_columns)) != nrow(expected) ||
    any(!is.na(primary$error) | !is.finite(primary$ARI))) {
  stop("Expected 20 successful primary ARI scores per method and condition.")
}
primary$method <- factor(primary$method, levels = method_ids)

ari_boxplots <- function(data) {
  ggplot(data, aes(method, ARI)) +
    geom_hline(yintercept = 0, colour = "#9CA3AF", linewidth = 0.25) +
    geom_boxplot(
      aes(fill = method), width = 0.65, outlier.size = 0.75,
      colour = "#31343B", linewidth = 0.27
    ) +
    stat_summary(
      fun = mean, geom = "point", shape = 23, size = 1.55,
      stroke = 0.31, colour = "#20232A", fill = "white"
    ) +
    scale_fill_manual(values = method_colours, guide = "none") +
    scale_x_discrete(labels = method_labels, expand = expansion(add = 0.48)) +
    scale_y_continuous(
      breaks = seq(0, 1, by = 0.25), labels = c("0", "0.25", "0.50", "0.75", "1"),
      expand = expansion(mult = 0)
    ) +
    coord_cartesian(ylim = c(-0.045, 1.025)) +
    labs(x = NULL, y = "Adjusted Rand index") +
    theme_bw(base_size = 8.5, base_family = "sans") +
    theme(
      axis.text = element_text(size = 7.2, colour = "#20232A"),
      axis.ticks.x = element_blank(),
      axis.ticks.length = grid::unit(1.6, "pt"),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#E3E6EA", linewidth = 0.22),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "#A9AFB8", linewidth = 0.3),
      panel.spacing = grid::unit(4, "pt"),
      strip.background = element_rect(fill = "#F2F4F6", colour = "#A9AFB8",
                                      linewidth = 0.3),
      strip.text = element_text(size = 8, face = "bold", margin = margin(3, 3, 3, 3)),
      plot.margin = margin(2, 2, 2, 2)
    )
}

sim1 <- subset(primary, experiment == "Simulation_1")
sim1$configuration <- factor(
  sim1$condition, levels = unique(design_1$condition),
  labels = c("Reference (2, 2)", "Numeric-med. (6, 2)", "Numeric-high (10, 2)",
             "Categorical-high (2, 5)", "Joint-high (10, 5)")
)
sim1$arm <- factor(sim1$state, levels = c("signal", "null"),
                   labels = c("Signal", "Matched null"))
sim2 <- subset(primary, experiment == "Simulation_2")
sim2$sample_size <- factor(sim2$condition, levels = c("n500", "n1000"),
                           labels = c("N = 500", "N = 1000"))

sim3 <- subset(primary, experiment == "Simulation_3")
sim3$configuration <- factor(
  sim3$condition, levels = unique(design_3$condition),
  labels = c("N = 360, s = 0.20", "N = 360, s = 0.35",
             "N = 360, s = 0.50", "N = 720, s = 0.35")
)
sim3$arm <- factor(sim3$state, levels = c("aligned", "decoupled"),
                   labels = c("Aligned", "Decoupled"))

plots <- list(
  ari_boxplots(sim1) + facet_grid(configuration ~ arm),
  ari_boxplots(sim2) + facet_grid(~ sample_size),
  ari_boxplots(sim3) + facet_grid(configuration ~ arm)
)
heights <- c(17, 6.8, 13.8)
for (i in simulations) {
  ggsave(
    file.path(args[2], sprintf("r1_simulation_%d_boxplots.pdf", i)),
    plots[[i]], device = grDevices::pdf, width = 11.9, height = heights[i],
    units = "cm", useDingbats = FALSE
  )
}
