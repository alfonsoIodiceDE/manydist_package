# JSS paper source and replication

This directory is the repository source of truth for the JSS manuscript.
The Dropbox/Overleaf project is treated as a publication mirror.

## Ownership

- Package API facts come from roxygen comments in ../../manydist/R.
- Method and preset identifiers come from manydist::dist_methods_tbl().
- Paper-only method formulas live in data/method-metadata.csv.
- The survey of related software lives in data/related-software.csv.
- article.qmd owns the manuscript narrative.
- article.qmd owns the current executable paper examples; build_submission.R
  extracts all of them into article_jss.R, which must not be edited by hand.
- replicate.R owns the older, partial generated/ scaffold. It does not reproduce
  all examples in the current manuscript.
- dist/overleaf is generated and must not be edited by hand.

## First-time workflow

From the repository root:

~~~sh
Rscript paper/jss/validate.R
Rscript paper/jss/replicate.R
~~~

After installing the Quarto CLI:

~~~sh
quarto render paper/jss/article.qmd
Rscript paper/jss/bundle_overleaf.R
Rscript paper/jss/build_submission.R
~~~

The final command refreshes dist/submission/ with the current PDF, Quarto and
LaTeX sources, referenced figures, local CSV inputs, a synchronized R script,
a newly built manydist source archive, session information, and checksums.
The same files are collected in dist/jss-submission.zip. This does not publish
or upload anything, and leaves historical root-level
package archives untouched. All reviewer decisions must still be resolved
before this working snapshot is uploaded.

For a paper-only revision, `Rscript paper/jss/build_submission.R --reuse-package`
retains the existing submission package archive after verifying its checksum.

Run `Rscript article_jss.R` from the extracted submission folder, in a fresh R
session with the supplied package and the paper dependencies installed. The
script prints the analyses, collects plots in replication-output/figures.pdf,
checks both penguin prediction equivalences, and writes the classification
tables (including paired balanced-accuracy differences by fold) and session
information. Quarto rendering remains the way to reproduce
the exact typeset tables and figure dimensions.

The optional _targets.R entry point runs the same replication function after
the R package "targets" has been installed. It is not required for the
zero-dependency replication entry point above.

## Recorded replication time

For the short JSS upload on 2026-12-17, `Rscript --vanilla article_jss.R`
ran in **30.832 seconds elapsed** on an arm64 Mac with macOS 27.2.1 and
R 4.6.0. The archive was installed in a separate library; the timed run used
only the standalone script and its data folder in a fresh directory. It
includes cross-validation and figure/table output but excludes installation,
typesetting and trimming plot margins. All seven plots matched the manuscript
after trimming. This is a single replication run, not a benchmark.

- Upload script MD5: `01baf92d3e44f45c7c868638f05df582`.
- Upload source tarball MD5: `7e6b9fbb1800a24ae8672352d7a160b8`.
- Uploads only: `dist/jss-upload/`. Metadata for the form: `dist/jss-metadata.md`.
- After rendering the short review draft, run `Rscript --vanilla render_submission_pdf.R`
  here to rebuild the clean PDF. This does not rebuild the software or
  replication ZIP. The standalone script in `dist/replication/` uses the
  paper's figure dimensions and a separate PDF per figure. If the analyses
  change, synchronise that script, rerun it and rebuild its ZIP before upload.
- The upload archive differs from the review package only by normalising
  six source comments to ASCII. Parsed code in all 71 R and test files was
  checked against the working source.

## Earlier replication time (long draft)

On 2026-12-09 one complete run of `Rscript --vanilla article_jss.R` took
**5 minutes 10 seconds elapsed** (310.33 s) on an arm64 Mac with macOS 27.2.1,
R 4.6.0 and the supplied manydist 0.5.2 archive. This includes the five-fold
tuning, figures, tables and output files, but not package installation or
typesetting the manuscript. A separate manuscript render was running concurrently.
This is an indication of replication time, not a performance benchmark.
Script MD5: `87c347946202ec1617027447359284be`.

## Generated files

The replication run writes only below generated/. Rendering writes below
dist/. Every generated artifact is included in generated/manifest.csv with
an MD5 checksum. The session information is stored alongside the numerical
results.

The older partial scaffold generates the shared penguin data, distance
specifications, method registries, core distance summaries, and the MDS
figure. Its historical migration checklist is in MIGRATION.md; it must not be
used as evidence that all current manuscript results have been reproduced.

