# Reconstruct the reported relative interaction increment for the original
# saved fit. Each selected binary variable has only one between-level score.
src <- readLines("explore_iranian_churn.R")
end_setup <- match("data <- prepared$x", src)
stopifnot(!is.na(end_setup))
eval(parse(text = src[seq_len(end_setup)]), envir = .GlobalEnv)
fit <- readRDS(file.path(raw_data_directory, "Iranian_churn_final_components.rds"))
screen <- fit$gated_screen
active <- subset(screen$gate, detected)
numerical <- vapply(data, is.numeric, logical(1))
mean_distance <- function(x) {
  result <- manydist::mdist(x, preset = "custom", method_num = "pc_scores",
    method_cat = "tvd", commensurable = FALSE, interaction = FALSE,
    ncomp = sum(numerical))
  mean(as.dist(result$distance))
}
mismatch <- vapply(data[active$variable], function(x) {
  counts <- table(x)
  stopifnot(length(counts) == 2L)
  prod(counts) / choose(length(x), 2)
}, numeric(1))
relative <- mean_distance(data[numerical]) / mean_distance(data) *
  mean(active$statistic * mismatch) * analysis_parameters$distance$gamma
summary <- data.frame(dataset = "Iranian Churn", n = screen$n,
  active_variables = paste(active$variable, collapse = ", "),
  relative_increment = relative, neighbourhood_overlap = screen$neighbourhood_overlap)
write.csv(summary, file.path(raw_data_directory, "Iranian_churn_diagnostics.csv"), row.names = FALSE)
print(summary)
