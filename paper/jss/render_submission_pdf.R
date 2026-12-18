# Run in paper/jss after rendering article_short.qmd. Leave the review copy intact.
source_tex <- "article_short.tex"
stopifnot(file.exists(source_tex), file.exists("article_short.pdf"),
          file.mtime("article_short.pdf") >= file.mtime("article_short.qmd"))
out <- file.path("dist", "jss-upload")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
work <- tempfile("jss-typeset-")
dir.create(work)
stopifnot(all(file.copy(c("jss.cls", "jss.bst", "jsslogo.jpg",
                          "manydist_refs.bib", "article_short_files"),
                        work, recursive = TRUE)))
tex <- readLines(source_tex, warn = FALSE)
# Preserve grouping, actual plot colours, link styling and the grey code boxes.
tex <- tex[!grepl("^\\\\definecolor\\{(reviewcoral|michelgreen|authorteal|assocrevision)\\}", tex)]
tex <- tex[!startsWith(tex, "\\newcommand{\\new}[1]")]
tex <- gsub("\\\\hypersetup\\{[^{}]*(michelgreen|reviewcoral|authorteal)[^{}]*\\}", "", tex)
tex <- gsub("\\\\(?:text)?color\\{(?:michelgreen|reviewcoral|authorteal|blue)\\}",
            "{}", tex, perl = TRUE)
tex <- sub("The  Package}", "The manydist Package}", tex, fixed = TRUE)
stopifnot(!any(grepl("reviewcoral|michelgreen|authorteal|assocrevision", tex)))
writeLines(tex, file.path(work, "manydist.tex"))
compile <- function() {
  old <- setwd(work)
  on.exit(setwd(old))
  for (program in c("pdflatex", "bibtex", "pdflatex", "pdflatex", "pdflatex")) {
    args <- if (program == "bibtex") "manydist" else
      c("-interaction=nonstopmode", "-halt-on-error", "manydist.tex")
    result <- system2(program, args, stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(result, "status"))) stop(substr(paste(tail(result, 12), collapse = "\n"), 1, 960))
  }
  log <- readLines("manydist.log", warn = FALSE)
  issues <- grep("Overfull|undefined references|undefined citations|Rerun to get|multiply defined", log, value = TRUE)
  if (length(issues)) stop(paste(issues, collapse = "\n"))
  message(grep("Output written", log, value = TRUE))
}
compile()
stopifnot(file.copy(file.path(work, "manydist.pdf"), out, overwrite = TRUE))
