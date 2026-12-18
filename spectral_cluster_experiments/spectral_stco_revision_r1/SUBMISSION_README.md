# Association-Based Spectral Clustering for Mixed-Type Data with Cross-Type Interactions

Supplementary analyses for *Statistics and Computing*  
Alfonso Iodice D’Enza, Cristina Tortora and Francesco Palumbo  
Correspondence: iodicede@unina.it

## Read the results

Open `R1_simulations.html` or `R1_real_data.html` in the analysis directory, `spectral_cluster_experiments/spectral_stco_revision_r1`. The simulation report summarizes all 400 saved data sets, with 20 replicates per condition and six dissimilarities. The real-data report includes the wider benchmark comparison and ends with the two manuscript tables for Star, South African Heart and Iranian Churn.

## Render the reports

Extract the entire archive, retaining the directory structure. The reports load the included R source for manydist 0.5.2. Use R with the package dependencies specified in `manydist/DESCRIPTION`. From the extracted root, the following R commands install dependencies:

```r
install.packages(c("remotes", "devtools", "digest", "knitr", "mclust", "mvtnorm", "yaml",
                   "nnet", "clustMixType", "kamila", "FPDclustering", "palmerpenguins",
                   "ggplot2", "cowplot"))
remotes::install_deps("manydist", dependencies = NA, upgrade = "never")
```

With Quarto installed, run the following in a terminal:

```sh
cd spectral_cluster_experiments/spectral_stco_revision_r1
quarto render R1_simulations.qmd
quarto render R1_real_data.qmd
```

Both reports default to reading saved fits. The R session information is printed in each report. Individual saved runs also record their software versions where available.

## Reproduce the fits and figures

Run the following commands from the analysis directory. To regenerate fits, work in another extracted copy. In the corresponding Quarto file, set `execution$run_experiments` to `TRUE` in the first chunk and choose a new `output_directory` to avoid reusing completed fits. The full simulation includes 499 permutations per primary gate. Rendering the reports with their supplied defaults is much faster.

For the three simulation boxplots and the panel illustrating the data-generating mechanisms:

```sh
mkdir -p figures
Rscript plot_r1_simulation_boxplots.R results/R1_simulations/2121fa014548 figures
Rscript plot_r1_simulation_structure.R results/R1_simulations/2121fa014548 figures
```

The real-data Quarto analysis defines the common preprocessing, clustering and validation functions. Its main run includes Star and South African Heart. The reported Star partition pools Red Dwarf and Brown Dwarf. For the label-free diagnostics in these two data sets, run `Rscript run_label_free_diagnostics.R` after fitting the main real-data analysis. The saved per-dataset diagnostic files are in `results/R1_label_free_diagnostics`.

Iranian Churn uses the full sample of 3,150 observations. Its companion scripts read the shared functions from the real-data Quarto file. To regenerate its gate, spectral fits, classification comparison, other benchmarks and relative interaction increment in order:

```sh
Rscript explore_iranian_churn.R 499 3150
Rscript run_iranian_churn_final_components.R
Rscript summarize_iranian_churn.R
quarto render R1_real_data.qmd
```

The saved Iranian Churn outputs are in `data/real_data`. The data come from the UCI Iranian Churn dataset (doi:10.24432/C5JW3Z). The other empirical data sources and variable definitions are listed in the real-data report.
