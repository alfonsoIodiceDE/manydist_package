script_argument <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_argument) != 1L) {
  stop("bundle_overleaf.R must be run with Rscript.", call. = FALSE)
}

script_file <- sub("^--file=", "", script_argument)
paper_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
source(file.path(paper_dir, "R", "paths.R"))

ensure_output_dirs(paper_dir)
bundle_dir <- paper_path("dist", "overleaf", root = paper_dir)
rendered_candidates <- c(
  paper_path("article.tex", root = paper_dir),
  paper_path("dist", "article.tex", root = paper_dir)
)
rendered_tex <- rendered_candidates[file.exists(rendered_candidates)][1]

if (length(rendered_tex) == 0L || is.na(rendered_tex)) {
  stop(
    "Missing rendered TeX file. Checked: ",
    paste(rendered_candidates, collapse = ", "),
    ". Render article.qmd before creating the Overleaf bundle.",
    call. = FALSE
  )
}

files <- c(
  rendered_tex,
  paper_path("manydist_refs.bib", root = paper_dir),
  paper_path("jss.cls", root = paper_dir),
  paper_path("jss.bst", root = paper_dir),
  paper_path("jsslogo.jpg", root = paper_dir)
)

missing <- files[!file.exists(files)]
if (length(missing)) {
  stop("Missing rendered/template files: ", paste(missing, collapse = ", "),
       call. = FALSE)
}

copied <- file.copy(files, bundle_dir, overwrite = TRUE)
if (!all(copied)) {
  stop(
    "Could not copy every Overleaf bundle file: ",
    paste(basename(files[!copied]), collapse = ", "),
    call. = FALSE
  )
}

# Preserve the paths written by Pandoc rather than flattening figure names.
tex <- paste(readLines(rendered_tex, warn = FALSE), collapse = "\n")
matches <- regmatches(tex, gregexpr(
  "\\\\includegraphics(?:\\[[^]]*\\])?\\{[^}]+\\}", tex, perl = TRUE
))[[1]]
figures <- unique(sub(".*\\{([^}]+)\\}$", "\\1", matches))
for (relative in figures) {
  candidates <- file.path(c(paper_dir, file.path(paper_dir, "dist")), relative)
  source <- candidates[file.exists(candidates)][1]
  if (is.na(source)) {
    stop("Missing figure referenced by article.tex: ", relative, call. = FALSE)
  }
  destination <- file.path(bundle_dir, relative)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(source, destination, overwrite = TRUE)) {
    stop("Could not copy figure: ", relative, call. = FALSE)
  }
}

cat("Overleaf bundle written to ", bundle_dir, "\n", sep = "")
