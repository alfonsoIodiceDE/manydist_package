# Run from the revision directory:
# Rscript plot_r1_simulation_structure.R <saved-run-directory> <figure-directory>
library(ggplot2)
library(cowplot)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !all(dir.exists(args))) {
  stop("Supply the saved-run directory and an existing figure directory.")
}

# Reuse only the parameter and data-generation chunks of the analysis.
analysis <- readLines("R1_simulations.qmd")
read_chunk <- function(label) {
  start <- which(analysis == paste("#| label:", label))
  stopifnot(length(start) == 1L)
  end <- which(seq_along(analysis) > start & analysis == "```")[1L]
  parse(text = analysis[seq.int(start + 1L, end - 1L)])
}
eval(read_chunk("analysis-parameters"))
`%||%` <- function(x, y) if (is.null(x)) y else x
generators <- c(
  moon_generator = "moon_scaling/R/generator.R",
  full_scenarios = "full/R/scenarios.R",
  structured_generator = "structured_blocks_pilot/R/generator.R"
)
invisible(lapply(generators, source))
eval(read_chunk("generate-task-data"))

read_task <- function(key) {
  saved <- readRDS(file.path(args[1], paste0(key, "__rep001.rds")))
  stopifnot(
    saved$task$replicate == 1L,
    unname(tools::md5sum(generators)) == saved$source_hashes[names(generators)]
  )
  saved$task
}

colours <- c("#0072B2", "#CC5500", "#00856A")
figure_theme <- theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e4e7eb", linewidth = 0.23),
    panel.border = element_rect(colour = "#a4aab1", linewidth = 0.32),
    axis.text = element_text(colour = "#31363c", size = 7.5),
    axis.title = element_text(size = 8.5),
    axis.ticks.length = grid::unit(2, "pt"),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 8, face = "bold"),
    legend.key.size = grid::unit(10, "pt"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(3, 5, 2, 5),
    strip.background = element_rect(fill = "#f0f2f4", colour = "#a4aab1",
                                    linewidth = 0.32),
    strip.text = element_text(size = 8, face = "bold")
  )

# Simulation 1: the two coordinates and the categorical arc band.
moon_task <- read_task("Simulation_1__reference__signal")
moons <- r1_generate_task_data(moon_task)
moon_data <- moons$x[c("V1", "V2", "band")]
moon_data$moon <- factor(sub(" x .*", "", as.character(moons$truth)),
                         levels = c("upper", "lower"),
                         labels = c("Upper", "Lower"))
stopifnot(!anyNA(moon_data$moon), nlevels(moons$truth) == 6L)
moon_plot <- ggplot(moon_data, aes(V1, V2, colour = band, shape = moon)) +
  geom_point(size = 1.05, alpha = 0.76) +
  scale_colour_manual(values = colours) +
  scale_shape_manual(values = c(16, 17)) +
  coord_equal() +
  labs(x = expression(V[1]), y = expression(V[2]), colour = "Arc band",
       shape = "Moon") +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  figure_theme +
  theme(legend.position = "right")

# Simulation 2: the three recursively generated coordinates and a direct
# view of the generating equation for V2.
recursive <- r1_generate_task_data(read_task("Simulation_2__n500__interaction"))
recursive_data <- recursive$x[c("V1", "V2", "V3")]
recursive_data$predictor <- rowSums(recursive$x[paste0("V", 3:6)])
coefficient <- recursive$diagnostics$coefficient_matrix[
  cbind(as.integer(recursive$x$C1), as.integer(recursive$x$C2))
]
recursive_data$beta <- factor(coefficient, levels = c(-0.4, 0.5, 0.8))
stopifnot(isTRUE(all.equal(recursive_data$V2,
                           coefficient * recursive_data$predictor +
                             8 * (coefficient == 0.5))))
recursive_pair <- function(x, y, x_label, y_label) {
  ggplot(recursive_data, aes(.data[[x]], .data[[y]], colour = beta)) +
    geom_point(size = 0.72, alpha = 0.63) +
    scale_colour_manual(values = colours) +
    labs(x = x_label, y = y_label, colour = expression(beta[ab])) +
    figure_theme
}
pairs <- list(
  recursive_pair("V1", "V2", expression(V[1]), expression(V[2])),
  recursive_pair("V1", "V3", expression(V[1]), expression(V[3])),
  recursive_pair("V2", "V3", expression(V[2]), expression(V[3])),
  recursive_pair("predictor", "V2", expression(V[3] + V[4] + V[5] + V[6]),
                 expression(V[2]))
)
recursive_legend <- get_legend(pairs[[1]] + theme(legend.position = "bottom"))
recursive_plot <- plot_grid(
  plot_grid(plotlist = lapply(pairs, function(p) p + theme(legend.position = "none")),
            ncol = 2, align = "hv", axis = "tblr"),
  recursive_legend, ncol = 1, rel_heights = c(1, 0.10)
)

# Simulation 3: a numerical pair common to both arms, plus four
# three-level categorical variables in each arm.
aligned <- r1_generate_task_data(read_task("Simulation_3__npg120_profile0-35__aligned"))
decoupled <- r1_generate_task_data(read_task("Simulation_3__npg120_profile0-35__decoupled"))
numeric_vars <- names(aligned$x)[vapply(aligned$x, is.numeric, logical(1))]
stopifnot(
  length(numeric_vars) == 12L,
  identical(aligned$x[numeric_vars], decoupled$x[numeric_vars]),
  identical(aligned$truth, decoupled$truth)
)
groups <- levels(aligned$truth)
group_labels <- paste("Group", seq_along(groups))
group_colours <- setNames(colours, group_labels)
# For V1 and V2 the generating correlations are positive, zero, and negative.
numeric_pair <- aligned$x[c("V1", "V2")]
numeric_pair$group <- factor(aligned$truth, levels = groups, labels = group_labels)
numeric_plot <- ggplot(numeric_pair, aes(V1, V2, colour = group)) +
  geom_point(size = 0.9, alpha = 0.70) +
  scale_colour_manual(values = group_colours, guide = "none") +
  facet_grid(~ group) +
  labs(x = expression(V[1]), y = expression(V[2]),
       title = "Continuous variables (same observations in both arms)") +
  figure_theme +
  theme(panel.spacing = grid::unit(2.5, "mm"),
        plot.title = element_text(size = 8, face = "bold"))

structured <- list(Aligned = aligned, Decoupled = decoupled)
vars <- names(aligned$x)[vapply(aligned$x, function(x) {
  is.factor(x) && nlevels(x) == 3L
}, logical(1))]
stopifnot(length(vars) == 4L)
pairs_3 <- combn(vars, 2L)
cramers_v <- function(x, y) {
  counts <- table(droplevels(x), droplevels(y))
  total <- sum(counts)
  expected <- outer(rowSums(counts), colSums(counts)) / total
  sqrt(sum((counts - expected)^2 / expected) / (total * (min(dim(counts)) - 1)))
}
associations <- do.call(rbind, lapply(names(structured), function(arm) {
  sim <- structured[[arm]]
  do.call(rbind, lapply(levels(sim$truth), function(group) {
    data <- sim$x[sim$truth == group, vars]
    values <- apply(pairs_3, 2L, function(pair) {
      cramers_v(data[[pair[1]]], data[[pair[2]]])
    })
    data.frame(arm, group, x = pairs_3[1, ], y = pairs_3[2, ], value = values)
  }))
}))
associations$arm <- factor(associations$arm, levels = names(structured))
associations$group <- factor(associations$group, levels = groups, labels = group_labels)
association_plot <- ggplot(associations, aes(x, y, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", value),
                colour = ifelse(value >= 0.50, "white", "#23282e")), size = 2.65) +
  scale_colour_identity() +
  scale_fill_gradient(low = "#f4f8fb", high = "#16547a", limits = c(0, 1),
                      breaks = c(0, 0.25, 0.50, 0.75, 1)) +
  scale_x_discrete(limits = vars[-length(vars)], expand = expansion(add = 0.5)) +
  scale_y_discrete(limits = rev(vars[-1]), expand = expansion(add = 0.5)) +
  facet_grid(arm ~ group) +
  coord_fixed() +
  labs(x = NULL, y = NULL, fill = "Cramer's V",
       title = "Categorical associations within each numerical group") +
  guides(fill = guide_colourbar(title.position = "top",
                               barwidth = grid::unit(38, "mm"),
                               barheight = grid::unit(2, "mm"))) +
  figure_theme +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        legend.position = "bottom", panel.spacing = grid::unit(2.5, "mm"),
        plot.title = element_text(size = 8, face = "bold"))
colour_group_headers <- function(plot) {
  plot_table <- ggplotGrob(plot)
  headers <- which(startsWith(plot_table$layout$name, "strip-t-"))
  headers <- headers[order(plot_table$layout$l[headers])]
  stopifnot(length(headers) == length(group_colours))
  for (i in seq_along(headers)) {
    header <- plot_table$grobs[[headers[i]]]$grobs[[1L]]
    background <- which(vapply(header$children, inherits, logical(1), "rect"))
    stopifnot(length(background) == 1L)
    colour <- group_colours[[i]]
    header$children[[background]]$gp$fill <- grDevices::adjustcolor(colour, alpha.f = 0.18)
    header$children[[background]]$gp$col <- colour
    plot_table$grobs[[headers[i]]]$grobs[[1L]] <- header
  }
  plot_table
}
structured_plot <- plot_grid(colour_group_headers(numeric_plot),
                             colour_group_headers(association_plot), ncol = 1,
                             rel_heights = c(4.1, 7.5))

with_heading <- function(title, plot) {
  heading <- ggdraw() + draw_label(title, x = 0.02, hjust = 0,
                                   size = 10, fontface = "bold")
  plot_grid(heading, plot, ncol = 1, rel_heights = c(0.085, 1))
}
titles <- c(
  "Simulation 1: Two moons",
  "Simulation 2: Category-dependent numerical structure",
  "Simulation 3: Numerical and categorical structure"
)
plots <- list(moon_plot, recursive_plot, structured_plot)
save_pdf <- function(name, plot, height) {
  ggsave(file.path(args[2], name), plot, device = grDevices::pdf, width = 11.9,
         height = height, units = "cm", bg = "white", useDingbats = FALSE)
}
heights <- c(6.3, 8.5, 12.8)
for (i in seq_along(plots)) {
  save_pdf(sprintf("r1_simulation_%d_structure.pdf", i),
           with_heading(titles[i], plots[[i]]), heights[i])
}
overview_plots <- list(moon_plot, pairs[[4]] + theme(legend.position = "right"),
                       structured_plot)
panels <- Map(function(letter, title, plot) {
  with_heading(paste0("(", letter, ") ", title), plot)
}, letters[1:3], titles, overview_plots)
combined <- plot_grid(plotlist = panels, ncol = 1, rel_heights = c(4.1, 3.8, 11.1))
save_pdf("r1_simulation_structure_panels.pdf", combined, 19)
