# On the use of presets

## 1 Setup

``` r

library(manydist)
library(dplyr)
library(tidyr)
library(kableExtra)
```

We use the `palmerpenguins` data for illustration.

``` r

penguins_small <- palmerpenguins::penguins |>
  dplyr::select(-year) |>
  tidyr::drop_na()
```

## 2 Two types of presets

Some presets are mainly convenient shortcuts for combinations of
[`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
arguments. For example, the `"u_dep"` preset corresponds to an unbiased
association-aware distance construction using categorical association
information, numerical preprocessing, and commensurability.

The available presets can be listed from
[`dist_methods_tbl()`](https://alfonsoiodicede.github.io/manydist_package/reference/dist_methods_tbl.md).

``` r

dist_methods_tbl() |>
  dplyr::filter(argument == "preset", method != "custom") |>
  dplyr::select(
    preset = method,
    response_aware,
    engine
  ) |>
  kableExtra::kbl()
```

| preset    | response_aware | engine        |
|:----------|:---------------|:--------------|
| euclidean | FALSE          | manydist      |
| gower     | FALSE          | manydist      |
| hl        | FALSE          | manydist      |
| u_dep     | TRUE           | manydist      |
| u_dep_bw  | TRUE           | manydist      |
| u_indep   | FALSE          | manydist      |
| u_mix     | TRUE           | manydist      |
| dkss      | FALSE          | kdml          |
| gudmm     | FALSE          | external_port |
| mod_gower | FALSE          | external_port |

The `engine` column helps distinguish presets implemented directly in
`manydist` from presets based on external constructions or ports. For
example, `"u_indep"`, `"u_dep"`, `"u_mix"`, and `"hl"` are implemented
directly in `manydist`, whereas `"dkss"` uses the `kdml` implementation
and `"gudmm"` and `"mod_gower"` are external ports.

## 3 Presets as argument shortcuts

For a custom
[`mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/mdist.md)
call, the default numerical preprocessing is `"none"` when
`commensurable = TRUE`: variable-wise affine scaling would cancel when
each contribution is divided by its training mean. With
`commensurable = FALSE`, the default remains `"std"`. Explicit choices
are retained. The commensurable `"u_indep"` and `"u_mix"` presets
likewise use `"none"`; PCA-based presets retain `"pc_scores"`, and
`"euclidean"` and `"hl"` retain `"std"`.

Consider the `"u_dep"` preset, which computes an unbiased
association-aware distance measure.

``` r

x_penguins <- penguins_small |>
  dplyr::select(-species)

d_u_dep_preset <- mdist(
  x_penguins,
  preset = "u_dep"
)

d_u_dep_explicit <- mdist(
  x_penguins,
  method_cat = "tvd",
  method_num = "pc_scores",
  commensurable = TRUE
)

all.equal(
  as.matrix(d_u_dep_preset$distance),
  as.matrix(d_u_dep_explicit$distance)
)
```

    [1] TRUE

The result shows that, in this case, the preset is equivalent to the
corresponding explicit specification of `method_cat`, `method_num`, and
`commensurable`.

The separate `"u_dep_bw"` preset retains the association-aware
categorical construction of `"u_dep"` but changes the numerical
construction. After standardizing the original numerical variables, it
rotates the data to principal-component coordinates and whitens the
retained scores. It then computes one Manhattan distance for the
complete numerical block and multiplies that matrix by

\[ , \]

where the mean is calculated over distinct training pairs. Thus the
numerical block has training mean `p_num`, even if fewer than `p_num`
components are retained. The fitted PCA transformation and block scale
are reused for new observations. This differs from `"u_dep"`, which
commensurates the numerical principal-component contributions
separately.

The same block treatment is available without a preset:

``` r

mdist(
  x,
  method_cat = "tvd",
  method_num = "pc_scores",
  commensurable = TRUE,
  block_comm = TRUE
)
```

`block_comm` defaults to `FALSE`; switching it on also enables
whitening, as in `"u_dep_bw"`. With a custom specification, the
categorical method can be chosen independently. The same argument is
available in
[`step_mdist()`](https://alfonsoiodicede.github.io/manydist_package/reference/step_mdist.md).

## 4 Presets based on specific distance constructions

Other presets are not merely combinations of the basic arguments above.
Instead, they correspond to specific distance constructions,
implementations, or external ports. For example, the `"mod_gower"`
preset computes a modified version of Gower’s distance.

``` r

d_mod_gower <- mdist(
  x_penguins,
  preset = "mod_gower"
)

d_mod_gower
```

    MDist object
      preset : mod_gower
      number of observations : 333
      number of continuous variables   : 4
      number of categorical variables   : 2 

Similarly, presets such as `"gower"`, `"gudmm"`, and `"dkss"` refer to
specific distance constructions. In these cases, the preset identifies
the distance method itself, rather than simply selecting a combination
of `method_cat`, `method_num`, and `commensurable`.

The `"euclidean"` preset is slightly different: it uses a dedicated
preprocessing strategy, converting categorical variables into one-hot
dummy variables before computing Euclidean distances on the column-wise
standardized dataset.

We can compare it with the standard Euclidean distance obtained from
[`dist()`](https://rdrr.io/r/stats/dist.html) on the numerical variables
only, provided that the numerical variables are standardized first.

``` r

x_penguins_num <- penguins_small |>
  dplyr::select(where(is.numeric))

d_euc_mdist <- mdist(
  x_penguins_num,
  preset = "euclidean"
)

d_euc_dist <- dist(
  x_penguins_num |>
    dplyr::mutate(
      dplyr::across(
        dplyr::everything(),
        ~ as.numeric(scale(.x))
      )
    ),
  method = "euclidean"
)

all.equal(
  as.matrix(d_euc_mdist$distance),
  as.matrix(d_euc_dist)
)
```

    [1] TRUE

The default remains `method_num = "std"`, so the numerical-only
Euclidean preset agrees with
[`dist()`](https://rdrr.io/r/stats/dist.html) applied after
standardization. When all predictors are numeric, however, `method_num`
can be overridden. For example, `method_num = "none"` skips numerical
preprocessing and reproduces ordinary Euclidean distance on the original
variables.

``` r

d_euc_unscaled <- mdist(
  x_penguins_num,
  preset = "euclidean",
  method_num = "none"
)

d_euc_dist_unscaled <- dist(
  x_penguins_num,
  method = "euclidean"
)

all.equal(
  as.matrix(d_euc_unscaled$distance),
  as.matrix(d_euc_dist_unscaled)
)
```

    [1] TRUE

For numerical-only inputs, the supported choices are `"none"`, `"std"`,
`"range"`, `"robust"`, and `"pc_scores"`. This override is restricted to
numerical-only data. When categorical variables are present, the
`"euclidean"` preset retains its standard preprocessing strategy:
categorical variables are one-hot encoded and `method_num = "std"` is
used.
