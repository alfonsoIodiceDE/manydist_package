# Default: the original project snapshot. Use --short for the standalone
# article_short.qmd, its local render and a separate review snapshot.
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this script with Rscript.", call. = FALSE)
}
paper_dir <- dirname(normalizePath(sub("^--file=", "", script_argument)))
repo_dir <- normalizePath(file.path(paper_dir, "..", ".."))
short <- "--short" %in% commandArgs(TRUE)
stem <- if (short) "article_short" else "article"
snapshot <- if (short) "submission-short" else "submission"
submission_dir <- file.path(paper_dir, "dist", snapshot)
dir.create(submission_dir, recursive = TRUE, showWarnings = FALSE)

copy_file <- function(source, relative) {
  destination <- file.path(submission_dir, relative)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(source, destination, overwrite = TRUE)) {
    stop("Could not copy ", source, call. = FALSE)
  }
}
copy_tree <- function(source, relative) {
  files <- list.files(source, recursive = TRUE, full.names = TRUE,
                      all.files = TRUE, no.. = TRUE)
  files <- files[!file.info(files)$isdir]
  for (file in files) {
    path <- substring(file, nchar(source) + 2L)
    copy_file(file, file.path(relative, path))
  }
}

render_dir <- if (short) paper_dir else file.path(paper_dir, "dist")
pdf <- file.path(render_dir, paste0(stem, ".pdf"))
qmd <- file.path(paper_dir, paste0(stem, ".qmd"))
if (!file.exists(pdf) || file.info(pdf)$mtime < file.info(qmd)$mtime) {
  stop("Render ", basename(qmd), " before building the submission snapshot.", call. = FALSE)
}

# Extract every R chunk, including hidden preparation and figure/table code.
extracted <- tempfile(fileext = ".R")
invisible(knitr::purl(qmd, output = extracted, documentation = 1, quiet = TRUE))
code <- readLines(extracted, warn = FALSE)
unlink(extracted)
header <- c(
  paste0("# Generated from ", basename(qmd), " by build_submission.R; do not edit by hand."),
  "# Run Rscript article_jss.R from the extracted submission folder.",
  "# Install the supplied manydist source package and dependencies first.",
  "options(width = 80, useFancyQuotes = FALSE)",
  ".jss_args <- grep('^--file=', commandArgs(FALSE), value = TRUE)",
  "if (length(.jss_args) == 1L) {",
  "  setwd(dirname(normalizePath(sub('^--file=', '', .jss_args))))",
  "}",
  "dir.create('replication-output', showWarnings = FALSE)",
  "grDevices::pdf('replication-output/figures.pdf', width = 7, height = 5)",
  ""
)
footer <- c(
  "",
  "# Checks and machine-readable outputs for the main learning examples.",
  "stopifnot(isTRUE(all.equal(data_preds, distance_preds)))",
  "stopifnot(isTRUE(all.equal(data_preds, workflow_preds$.pred_class)))",
  "utils::write.csv(classification_summary,",
  "  'replication-output/classification-summary.csv', row.names = FALSE)",
  "utils::write.csv(paired_wdi,",
  "  'replication-output/paired-wdi-folds.csv', row.names = FALSE)",
  "utils::write.csv(final_wdi_metrics,",
  "  'replication-output/test-metrics.csv', row.names = FALSE)",
  "utils::write.csv(confusion_table,",
  "  'replication-output/confusion-table.csv', row.names = FALSE)",
  "writeLines(utils::capture.output(utils::sessionInfo()),",
  "  'replication-output/session-info.txt')",
  "grDevices::dev.off()"
)
script <- file.path(if (short) submission_dir else paper_dir, "article_jss.R")
writeLines(c(header, code, footer), script)
invisible(parse(script))

# Keep the standalone draft independent of both the main project and Overleaf.
if (short) {
  for (name in c("article_short.qmd", "article_short.tex", "manydist_refs.bib",
                 "jss-code.lua", "jss.cls", "jss.bst", "jsslogo.jpg")) {
    copy_file(file.path(paper_dir, name), name)
  }
  copy_tree(file.path(paper_dir, "article_short_files", "figure-pdf"),
            file.path("article_short_files", "figure-pdf"))
} else {
  # Refresh the complete, path-preserving LaTeX export.
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(file.path(paper_dir, "bundle_overleaf.R")))
  if (status != 0L) stop("LaTeX export failed.", call. = FALSE)
  for (name in c("article.tex", "manydist_refs.bib",
                 "jss.cls", "jss.bst", "jsslogo.jpg")) {
    copy_file(file.path(paper_dir, "dist", "overleaf", name), name)
  }
  copy_tree(file.path(paper_dir, "dist", "overleaf", "article_files"),
            "article_files")
  for (name in c("article.qmd", "article_jss.R", "manydist_refs.bib",
                 "_quarto.yml", "jss-code.lua")) {
    copy_file(file.path(paper_dir, name), name)
  }
}
copy_file(pdf, basename(pdf))
copy_tree(file.path(paper_dir, "data"), "data")
copy_tree(file.path(paper_dir, "_extensions"), "_extensions")
writeLines(utils::capture.output(utils::sessionInfo()),
           file.path(submission_dir, "build-session-info.txt"))

version <- read.dcf(file.path(repo_dir, "manydist", "DESCRIPTION"))[1, "Version"]
# Paper-only revisions may keep the exact verified software archive.
if ("--reuse-package" %in% commandArgs(TRUE)) {
  pkg <- paste0("manydist_", version, ".tar.gz")
  previous <- utils::read.csv(file.path(submission_dir, "manifest.csv"))
  checksum <- previous$md5[previous$path == pkg]
  stopifnot(length(checksum) == 1L,
            identical(unname(tools::md5sum(file.path(submission_dir, pkg))), checksum))
} else {
  old_dir <- setwd(submission_dir)
  status <- system2(file.path(R.home("bin"), "R"), c(
    "CMD", "build", "--no-build-vignettes", "--no-manual", "--no-resave-data",
    shQuote(file.path(repo_dir, "manydist"))
  ))
  setwd(old_dir)
  if (status != 0L) stop("Package source build failed.", call. = FALSE)
}
instructions <- c(
  "# JSS submission snapshot", "",
  "This is a synchronized working snapshot, not an assertion that all reviewer",
  "comments or editorial checks have been completed. Review trackers and",
  "annotated PDFs are intentionally excluded.", "",
  "## Contents", "",
  "- article.pdf: rendered manuscript.",
  "- article.tex, manydist_refs.bib, JSS class/style/logo and",
  "  article_files/: LaTeX source with its referenced figures.",
  "- article.qmd, _quarto.yml, jss-code.lua and _extensions/: Quarto source.",
  "- article_jss.R and data/: all manuscript R chunks and local table inputs.",
  paste0("- manydist_", version, ".tar.gz: current package source."),
  "- build-session-info.txt and manifest.csv: build environment and checksums.", "",
  "## Replication", "",
  paste0("Install manydist_", version,
         ".tar.gz and its dependencies, plus the packages used by the paper:"),
  "tidymodels, palmerpenguins, workflowsets, workflows, yardstick, knitr,",
  "patchwork, dplyr, tidyr, purrr, readr, stringr, ggplot2, aricode, cluster,",
  "generics, tibble, recipes, parsnip, rsample and tune.",
  "Run Rscript article_jss.R in a fresh R session. It prints the computations,",
  "saves plots in replication-output/figures.pdf, checks both penguin prediction",
  "equivalences, and writes the classification tables and session information.",
  "The source data for the analyses are packaged with palmerpenguins and manydist;",
  "no live World Bank download is required.", "",
  "To reproduce the typeset tables, figure sizing and paper itself, install",
  "Quarto and LaTeX and run quarto render article.qmd. Alternatively compile",
  "article.tex with pdflatex, bibtex, then pdflatex twice."
)
if (short) {
  instructions <- gsub("article\\.", "article_short.", instructions)
  instructions <- sub("article_files/", "article_short_files/", instructions, fixed = TRUE)
  instructions <- sub("_quarto.yml, ", "", instructions, fixed = TRUE)
}
writeLines(instructions, file.path(submission_dir, "README.md"))

# Keep a single record of the timed run; omit it if the script has changed.
notes <- readLines(file.path(paper_dir, "README.md"), warn = FALSE)
timing_start <- match("## Recorded replication time", notes)
if (!is.na(timing_start)) {
  timing <- notes[timing_start:length(notes)]
  next_heading <- which(startsWith(timing, "## ") & seq_along(timing) > 1L)
  if (length(next_heading)) timing <- head(timing, next_heading[1L] - 1L)
  if (any(grepl(unname(tools::md5sum(script)), timing, fixed = TRUE))) {
    cat("\n", paste(timing, collapse = "\n"), "\n",
        file = file.path(submission_dir, "README.md"), append = TRUE, sep = "")
  }
}

files <- list.files(submission_dir, recursive = TRUE, full.names = TRUE,
                    all.files = TRUE, no.. = TRUE)
files <- files[!file.info(files)$isdir & basename(files) != "manifest.csv"]
manifest <- data.frame(
  path = substring(files, nchar(submission_dir) + 2L),
  bytes = unname(file.info(files)$size),
  md5 = unname(tools::md5sum(files))
)
utils::write.csv(manifest, file.path(submission_dir, "manifest.csv"),
                 row.names = FALSE)
archive <- file.path(paper_dir, "dist", paste0("jss-", snapshot, ".zip"))
temporary_archive <- tempfile(tmpdir = file.path(paper_dir, "dist"),
                              fileext = ".zip")
old_dir <- setwd(submission_dir)
status <- utils::zip(temporary_archive, c(manifest$path, "manifest.csv"),
                     flags = "-q")
setwd(old_dir)
if (status != 0L || !file.copy(temporary_archive, archive, overwrite = TRUE)) {
  stop("Could not create the submission ZIP archive.", call. = FALSE)
}
unlink(temporary_archive)
cat("Submission snapshot: ", submission_dir, "\n", sep = "")
cat("ZIP archive: ", archive, "\n", sep = "")
