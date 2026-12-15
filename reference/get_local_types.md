# Local Types within Regions via Weighted Gaussian Mixture Models

Refines each region of a `"pulse_regions"` object into *local types* by
fitting one membership-weighted Gaussian mixture model per region and
concatenating the weighted component probabilities into a single wide
matrix.

## Usage

``` r
# S3 method for class 'pulse_local_types'
print(x, ...)

get_local_types(
  env,
  regions,
  units = NULL,
  variables = NULL,
  non_value_cols = NULL,
  n_local_types = 1:9,
  cutoff = 0.1,
  weights = c("memberships", "cohesion"),
  model_name = c("VVV", "EEE", "VVI", "VII"),
  scale = TRUE,
  hc_use = "VARS",
  hc_max_units = 2000L,
  drop_constant = FALSE,
  weight_eps = 1e-06,
  prior = mclust::priorControl(),
  keep_models = TRUE,
  verbose = FALSE
)
```

## Arguments

- x:

  An object of class `"pulse_local_types"`.

- ...:

  Unused.

- env:

  A `data.frame` or `sf` object with one row per unit. Geometry is
  dropped automatically. With `units`, rows are matched to the region
  weights by the `ID` (or `id`) column, so row order does not matter and
  extra rows are ignored. Without `units`, rows must be in the row order
  of the region weights (graph vertex order); a warning says so once per
  session.

- regions:

  A `"pulse_regions"` object from
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md),
  a `"pulse_regions_tuning"` object from
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md),
  or a bare N x k numeric weight matrix.

- units:

  Optional. The unit IDs in the row order of the region weights, or the
  `igraph` object from
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
  (its `polygon_id` vertex attribute is used). Requires an `ID`/`id`
  column in `env`. Default `NULL`.

- variables:

  `NULL` (default) uses every numeric column of `env` except an
  `ID`/`id` column, columns in `non_value_cols`, and columns whose names
  start with `true_` (dropped with a message).

- non_value_cols:

  Character vector of identifier columns to exclude (e.g. `"ID"`).
  Default `NULL`.

- n_local_types:

  Candidate component counts. Either an integer vector (default `2:9`)
  shared by all regions, or a list with one integer vector per region,
  in column order of the region weights, e.g. `list(3, 2:5, 4)`. A
  length-1 element fixes that region's number of local types; its
  covariance model is still chosen by weighted BIC. Candidates larger
  than a region's core allows are dropped for that region (with a
  warning when given as a list); a region left with no candidate is an
  error.

- cutoff:

  Numeric in \\(0, 1\]\\. Weight at or above which a unit joins a
  region's core. Must exceed `weight_eps`. Default 0.1. Note that its
  meaning differs between the two `weights` settings: memberships shrink
  as \\k\\ grows (a mean membership at \\k = 20\\ is 0.05), whereas
  cohesion does not depend on \\k\\.

- weights:

  One of `"memberships"` (default; composition memberships \\\Pi\\, rows
  sum to 1) or `"cohesion"` (the fit's `cohesion`: mean co-association
  with the members of each region, rows do not sum to 1). Cohesion
  shrinks as a region grows, so large homogeneous regions get low
  weights and small cores; prefer `"memberships"`.

- model_name:

  Character vector of candidate mclust covariance models, compared by
  weighted BIC within each region. Default
  `c("VVV", "EEE", "VVI", "VII")`: full, shared full, diagonal,
  spherical. Pass `"VVV"` to reproduce the single-family behavior of
  earlier versions. `"EEI"` and `"EII"` are valid but excluded by
  default: weighted EM for equal-volume models can need ~40x more
  iterations than `"VVV"`. With a single predictor the names are mapped
  to `"E"`/`"V"`.

- scale:

  Logical. Standardize every predictor over all units before fitting
  (default `TRUE`), so results do not depend on predictor units. With
  `FALSE`, models whose fit depends on units (`"VVI"`, `"VII"` and the
  other diagonal or spherical families) are dropped from `model_name`.

- hc_use:

  Character scalar passed to
  [`hc`](https://mclust-org.github.io/mclust/reference/hc.html) as
  `use`. Set explicitly (default `"VARS"`) because the mclust default
  has changed between versions.

- hc_max_units:

  Integer \\\ge 2\\. Largest number of core units passed to
  [`hc`](https://mclust-org.github.io/mclust/reference/hc.html) per
  region. Larger cores are thinned to this many units, evenly spaced in
  unit order, because `hc()` needs quadratic memory; the other units
  start EM from a flat row. Default 2000, the mclust default `subset`
  size.

- drop_constant:

  Logical. How to handle a predictor that is constant within one
  region's core or active set, which would give that region a singular
  covariance. `FALSE` (default) keeps it everywhere and fits the
  affected regions with the mclust default prior whose `scale` is
  computed from the covariance of all units instead of the region's own
  units. `TRUE` drops it from *all* regions (the behavior of earlier
  versions), with a warning. Dropping is also used, with a warning, when
  `prior` is `NULL` or not the default prior. Predictors constant across
  all units are always dropped, with a warning.

- weight_eps:

  Numeric. Units with weight at or below this are excluded from a
  region's fit. Default 1e-6.

- prior:

  Prior passed to
  [`me.weighted`](https://mclust-org.github.io/mclust/reference/me.weighted.html).
  Default
  [`mclust::priorControl()`](https://mclust-org.github.io/mclust/reference/priorControl.html);
  `NULL` disables regularization (and forces `drop_constant = TRUE`
  behavior, see above).

- keep_models:

  Logical. Return the selected fits (with the large `$z` slot stripped).
  Default `TRUE`.

- verbose:

  Logical. Report progress. Default `FALSE`.

## Value

`print.pulse_local_types` returns `x` invisibly.

An object of class `"pulse_local_types"`: a list with

- `memberships`:

  N x sum(G_r) matrix, rows sum to 1.

- `weighted`:

  The same matrix before row normalization.

- `hard_labels`:

  Integer vector: column of the most probable local type within the
  unit's Level 1 hard region (`region_labels`), so
  `key$region[hard_labels] == region_labels`. `NA` for units without a
  Level 1 region (uncovered units under `prior_strength = Inf`).

- `region_labels`:

  Level 1 hard region per unit: the regions object's `hard_labels`, or
  the row argmax of a bare weight matrix. `NA` where the regions object
  has `NA`.

- `certainty`:

  `memberships` at `hard_labels`; `NA` where `hard_labels` is `NA`.

- `certainty_raw`:

  `weighted` at `hard_labels`.

- `entropy`:

  Normalized row entropy of `memberships`.

- `key`:

  Data frame mapping each column to its region and local type.

- `n_local_types`:

  Selected G per region.

- `BIC`:

  G x region matrix over all requested G: the best weighted BIC over
  covariance models for each G; `NA` where G was not a candidate for
  that region.

- `BIC_by_model`:

  G x model x region array of weighted BIC values; `NA` where a
  candidate was infeasible or failed.

- `model_names`:

  Selected covariance model per region.

- `models`:

  Selected fits, or `NULL`.

- `constant`:

  Logical predictor x region matrix: `TRUE` where the predictor is
  constant within the region and the region was fitted with the globally
  scaled prior.

- `variables`, `cutoff`, `weights`, `model_name`:

  Settings used (`model_name` = candidates).

- `scaling`:

  List `center`, `scale`; `NULL` if `scale = FALSE`.

## Details

For region \\r\\, every unit carries a weight \\w\_{ir}\\: its
membership in (or cohesion for) that region. Units with \\w\_{ir} \ge\\
`cutoff` form the region's *core* and provide the model-based
hierarchical initialization
([`hc`](https://mclust-org.github.io/mclust/reference/hc.html) +
[`hclass`](https://mclust-org.github.io/mclust/reference/hclass.html));
every other unit starts from a flat \\1/G\\ row. The core is used for
the start because boundary units mix two regions and would blur the
initial partition; EM then lets them in with their weights. The EM step
([`me.weighted`](https://mclust-org.github.io/mclust/reference/me.weighted.html))
then runs on all units with \\w\_{ir} \>\\ `weight_eps`, weighted by
\\w\_{ir}\\, so a unit informs a region's mixture in proportion to how
much it belongs to that region.

The number of components *and* the covariance model are chosen jointly
per region by weighted BIC, \\2\ell - p \log n\_{\mathrm{eff}}\\ with
\\n\_{\mathrm{eff}} = \sum_i w\_{ir}\\ over the fitted units. A (model,
G) candidate is only fitted if its parameter count \\p\\ is below
\\n\_{\mathrm{eff}}\\; this is what lets small regions fall back to
shared, diagonal or spherical covariances instead of failing.

The hierarchical initialization uses `"VVV"` when a region's core has
more units than predictors and `"EII"` otherwise. It is computed once
per region and shared by every candidate model, so all candidates start
from the same partition and BIC differences reflect the model, not the
start.

The membership of local type \\k\\ of region \\r\\ is \\w\_{ir}
z\_{irk}\\: Level 1 region membership × within-region type probability.
These products are returned as `weighted`. Summed over the local types
of region \\r\\, a row of `weighted` returns \\w\_{ir}\\, so local types
never change region memberships. Because each \\z_i\\ row sums to one,
the row sums of `weighted` equal \\\sum_r w\_{ir}\\ over regions with
\\w\_{ir} \>\\ `weight_eps`: close to 1 for `weights = "memberships"`
(exactly 1 only if no weight is at or below `weight_eps`) and
unconstrained for `weights = "cohesion"`. `memberships` is `weighted`
divided by its row sums, so its rows sum to 1; orphan rows (no weight
above `weight_eps`) stay zero.

Units with \\w\_{ir} \le\\ `weight_eps` are excluded from region \\r\\'s
fit and receive a zero in that region's columns. This is exact, not an
approximation: their contribution \\z\_{irk} w\_{ir}\\ is negligible by
construction, and it is what keeps the fit affordable at large \\N\\.

## See also

[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md),
[`me.weighted`](https://mclust-org.github.io/mclust/reference/me.weighted.html).

## Examples

``` r
set.seed(1)
n <- 200
env <- data.frame(ID = seq_len(n),
                  temp     = stats::rnorm(n),
                  slope    = stats::rnorm(n),
                  rainfall = stats::rnorm(n))
W <- matrix(stats::runif(n * 2), ncol = 2)
W <- W / rowSums(W)
res <- get_local_types(env, regions = W, units = env$ID,
                       n_local_types = 2:3)
res
#> <pulse_local_types>  200 units x 4 local types across 2 regions
#>   types per region: 2, 2
#>   weights = memberships | cutoff = 0.1 | 3 predictor(s)
#>   covariance model per region: VII x2
#>   mean certainty = 0.538 | mean normalised entropy = 0.726
```
