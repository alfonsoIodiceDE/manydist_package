.PHONY: validate replicate render bundle submission

validate:
	Rscript validate.R

replicate:
	Rscript replicate.R

render: replicate
	quarto render article.qmd

bundle: render
	Rscript bundle_overleaf.R

submission: render
	Rscript build_submission.R

