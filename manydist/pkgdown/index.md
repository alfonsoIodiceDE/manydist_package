<img src="man/figures/manydist_logo.png" align="left" width="220" alt="manydist logo"/>

# manydist

**Distance-Based Learning for Mixed-Type Data**

`manydist` provides tools for constructing, computing, and using
distance measures for numerical, categorical, and mixed-type data.

<br clear="left"/>

## Installation

This site documents **manydist 0.5.2**. To install the latest CRAN release:

``` r
install.packages(c("manydist", "palmerpenguins"))
```

If `packageVersion("manydist")` reports an earlier version, you can install
the development version from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("alfonsoIodiceDE/manydist_package", subdir = "manydist")
```

For the [nearest-neighbour workflow](articles/knn_workflows.html), also
install the packages used for resampling, tuning and evaluation:

``` r
install.packages(c("rsample", "workflows", "tune", "yardstick"))
```

## Setup

``` r
library(manydist)
library(palmerpenguins)
library(dplyr)
library(tidyr)
```

## Getting started

The main function in `manydist` is `mdist()`. It computes
dissimilarities for numerical, categorical, and mixed-type data.

We use the `penguins` data from the `palmerpenguins` package.

``` r
penguins_small <- palmerpenguins::penguins |>
  select(-year) |>
  drop_na()
```

A mixed-type dissimilarity can be computed with a preset. For example,
`preset = "gower"` computes a Gower-type dissimilarity.

``` r
D <- penguins_small |>
  select(-species) |>
  mdist(preset = "gower")

D
```

    ## MDist object
    ##   preset : gower
    ##   number of observations : 333
    ##   number of continuous variables   : 4
    ##   number of categorical variables   : 2
    ##   parameters:
    ##     - commensurability adjustment: FALSE

The resulting dissimilarity matrix can be inspected as follows.

``` r
as.matrix(D$distance)[1:5, 1:5] |>
  round(digits = 2)
```

    ##      1    2    3    4    5
    ## 1 0.00 0.21 0.25 0.24 0.07
    ## 2 0.21 0.00 0.07 0.09 0.25
    ## 3 0.25 0.07 0.00 0.06 0.26
    ## 4 0.24 0.09 0.06 0.00 0.23
    ## 5 0.07 0.25 0.26 0.23 0.00

Some presets can use a response variable. When a response is supplied,
it is used for response-aware distance construction and is not treated
as an ordinary predictor.

``` r
D_resp <- penguins_small |>
  mdist(
    response = species,
    preset = "u_dep"
  )

D_resp
```

    ## MDist object
    ##   preset : u_dep
    ##   number of observations : 333
    ##   number of continuous variables   : 4
    ##   number of categorical variables   : 2
    ##   parameters:
    ##     - categorical method: tvd
    ##     - numerical preprocessing: pc_scores
    ##     - commensurability adjustment: TRUE

The separate `"u_dep_bw"` preset uses the same categorical construction
as `"u_dep"`, but applies block-wise commensurability to the numerical
variables. It computes a Manhattan distance on whitened
principal-component scores and scales the complete numerical block so
that its mean over distinct training pairs equals the number of original
numerical variables.

Custom specifications can be defined by combining a categorical method,
a numerical preprocessing method, and a commensurability rule.

``` r
D_custom <- penguins_small |>
  select(-species) |>
  mdist(
    preset = "custom",
    method_cat = "matching",
    method_num = "std",
    commensurable = TRUE
  )

D_custom
```

    ## MDist object
    ##   preset : custom
    ##   number of observations : 333
    ##   number of continuous variables   : 4
    ##   number of categorical variables   : 2
    ##   parameters:
    ##     - categorical method: matching
    ##     - numerical preprocessing: std
    ##     - commensurability adjustment: TRUE
