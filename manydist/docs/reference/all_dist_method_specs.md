# Create a grid or table of \`mdist()\` method specifications

Construct a tibble of valid method specifications that can be passed to
\[benchmark_mdist()\] or iterated over manually to benchmark \[mdist()\]
across multiple configurations.

## Usage

``` r
all_dist_method_specs(
  method_cat = NULL,
  method_num = NULL,
  preset = NULL,
  commensurable = NULL,
  methods = NULL
)
```

## Arguments

- method_cat:

  Optional character vector restricting the categorical methods used in
  custom specifications.

- method_num:

  Optional character vector restricting the numerical preprocessing
  methods used in custom specifications.

- preset:

  \`NULL\` (the default) returns custom combinations only. A character
  vector selects named presets; \`"all"\` selects all named presets.
  Include \`"custom"\` explicitly to also return custom combinations,
  for example \`c("all", "custom")\`. Component filters apply only to
  custom rows.

- commensurable:

  Optional logical vector restricting the commensurable values used in
  custom specifications.

- methods:

  Optional list of individual specifications. Outer list names are
  optional. Each element must be a named list containing a \`preset\`,
  or custom \`method_cat\`, \`method_num\`, \`commensurable\`, and
  optionally \`block_comm\` arguments. Both custom entries and
  commensurable presets may set \`comm_eps\` as in \[mdist()\]. Missing
  bounds are recorded as \`NA\` when this column is present. Omitted
  custom arguments use the defaults of \[mdist()\]. Each element becomes
  one row, in the supplied order. Supplied names become display labels;
  unnamed presets use their preset names, and unnamed custom entries
  receive \`"custom_1"\`, \`"custom_2"\`, and so on. Generated labels
  are made unique. Cannot be combined with the grid-selection arguments.
  Arguments not supported by \[benchmark_mdist()\] are rejected rather
  than silently discarded.

## Value

A tibble where each row represents one valid \`mdist()\` specification.
The tibble contains \`preset\`, \`method_cat\`, \`method_num\`, and
\`commensurable\`. With \`methods\`, it also contains \`label\` and, if
supplied in any entry, \`block_comm\` and/or \`comm_eps\`.

## Details

Select named presets or construct custom specifications from the
categorical methods and numerical preprocessing options listed in
\[dist_methods_tbl()\]. Alternatively, convert an explicit list into a
benchmark specification table. This includes distance-only \`methods\`
lists supplied to \[compare_lovo_mdist()\], with the same optional names
and generated labels.

Rows with \`preset = "custom"\` use the explicit categorical, numerical,
and commensurability options. Named presets determine those settings
internally.

With \`commensurable = TRUE\`, custom grids retain only \`"none"\` and
\`"pc_scores"\` numerical preprocessing. Variable-wise affine scaling
cancels under commensurability, so \`"std"\` and \`"robust"\` are
omitted as redundant with \`"none"\`. Range scaling is also omitted from
commensurable grids; it clips new observations outside the training
range, so its equivalence on training data does not extend to all new
observations. These restrictions affect grid construction, not the
options accepted by \[mdist()\].

Named preset rows retain \`NA\` in their component columns: their
settings are determined by the preset. Supplying component filters
without requesting custom rows gives an error rather than silently
ignoring those filters.

With \`methods\`, no combinations are generated and no explicit
numerical scaling choices are removed. Supplied nonblank names must be
unique and are preserved unchanged, even when generated labels would
otherwise collide. Missing, \`NA\`, empty, and whitespace-only names are
treated as unnamed. Named presets cannot also specify component
arguments, since benchmarking uses the preset's settings. Custom
\`block_comm = TRUE\` requires \`method_num = "pc_scores"\` and
\`commensurable = TRUE\`. Response and clustering options belong in
\[benchmark_mdist()\], not in individual list entries.

## Examples

``` r
all_dist_method_specs()
#> # A tibble: 413 × 4
#>    preset method_cat method_num commensurable
#>    <chr>  <chr>      <chr>      <lgl>        
#>  1 custom HL         none       FALSE        
#>  2 custom HL         none       TRUE         
#>  3 custom HL         pc_scores  FALSE        
#>  4 custom HL         pc_scores  TRUE         
#>  5 custom HL         range      FALSE        
#>  6 custom HL         robust     FALSE        
#>  7 custom HL         std        FALSE        
#>  8 custom HLeucl     none       FALSE        
#>  9 custom HLeucl     none       TRUE         
#> 10 custom HLeucl     pc_scores  FALSE        
#> # ℹ 403 more rows
all_dist_method_specs(preset = c("gower", "u_indep", "u_dep"))
#> # A tibble: 3 × 4
#>   preset  method_cat method_num commensurable
#>   <chr>   <chr>      <chr>      <lgl>        
#> 1 gower   NA         NA         NA           
#> 2 u_dep   NA         NA         NA           
#> 3 u_indep NA         NA         NA           
all_dist_method_specs(preset = "all")
#> # A tibble: 10 × 4
#>    preset    method_cat method_num commensurable
#>    <chr>     <chr>      <chr>      <lgl>        
#>  1 euclidean NA         NA         NA           
#>  2 gower     NA         NA         NA           
#>  3 hl        NA         NA         NA           
#>  4 u_dep     NA         NA         NA           
#>  5 u_dep_bw  NA         NA         NA           
#>  6 u_indep   NA         NA         NA           
#>  7 u_mix     NA         NA         NA           
#>  8 dkss      NA         NA         NA           
#>  9 gudmm     NA         NA         NA           
#> 10 mod_gower NA         NA         NA           
all_dist_method_specs(preset = c("all", "custom"))
#> # A tibble: 423 × 4
#>    preset    method_cat method_num commensurable
#>    <chr>     <chr>      <chr>      <lgl>        
#>  1 euclidean NA         NA         NA           
#>  2 gower     NA         NA         NA           
#>  3 hl        NA         NA         NA           
#>  4 u_dep     NA         NA         NA           
#>  5 u_dep_bw  NA         NA         NA           
#>  6 u_indep   NA         NA         NA           
#>  7 u_mix     NA         NA         NA           
#>  8 dkss      NA         NA         NA           
#>  9 gudmm     NA         NA         NA           
#> 10 mod_gower NA         NA         NA           
#> # ℹ 413 more rows
all_dist_method_specs(method_cat = c("tvd", "le_and_ho"))
#> # A tibble: 14 × 4
#>    preset method_cat method_num commensurable
#>    <chr>  <chr>      <chr>      <lgl>        
#>  1 custom le_and_ho  none       FALSE        
#>  2 custom le_and_ho  none       TRUE         
#>  3 custom le_and_ho  pc_scores  FALSE        
#>  4 custom le_and_ho  pc_scores  TRUE         
#>  5 custom le_and_ho  range      FALSE        
#>  6 custom le_and_ho  robust     FALSE        
#>  7 custom le_and_ho  std        FALSE        
#>  8 custom tvd        none       FALSE        
#>  9 custom tvd        none       TRUE         
#> 10 custom tvd        pc_scores  FALSE        
#> 11 custom tvd        pc_scores  TRUE         
#> 12 custom tvd        range      FALSE        
#> 13 custom tvd        robust     FALSE        
#> 14 custom tvd        std        FALSE        

variants <- list(
  `My distance` = list(method_cat = "matching", method_num = "none", commensurable = TRUE),
  list(method_cat = "matching", method_num = "robust", commensurable = FALSE),
  list(preset = "gower")
)
# Labels: My distance, custom_1, gower
all_dist_method_specs(methods = variants)
#> # A tibble: 3 × 5
#>   preset method_cat method_num commensurable label      
#>   <chr>  <chr>      <chr>      <lgl>         <chr>      
#> 1 custom matching   none       TRUE          My distance
#> 2 custom matching   robust     FALSE         custom_1   
#> 3 gower  NA         NA         NA            gower      
```
