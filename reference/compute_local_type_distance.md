# Pairwise distances between local types

Pairwise distances between local types

## Usage

``` r
compute_local_type_distance(
  local,
  method = c("bhattacharyya", "wasserstein", "empirical"),
  env = NULL,
  n_sample = 20000L,
  variables = NULL,
  seed = NULL
)
```

## Arguments

- local:

  A `"pulse_local_types"` object.

- method:

  `"bhattacharyya"` (default) turns the overlap of the two fitted
  densities into a Hellinger distance, \\\sqrt{1 - e^{-B}}\\, bounded in
  \\\\\[0,1\\\]\\ and directly readable as "how much do these two types
  describe the same conditions". `"wasserstein"` is unbounded and keeps
  discriminating between types that barely overlap, which matters if you
  later reuse this matrix as a ground metric. `"empirical"` weights the
  comparison by where units actually are in predictor space, so two
  types whose Gaussians overlap in a region of the space that is empty
  do not count as similar; it needs `env`.

- env:

  Predictor data for `method = "empirical"`: a data frame, `sf` object
  or matrix, one row per unit, in original units. Columns are matched by
  name to `local$variables`; column order and extra columns do not
  matter.

- n_sample:

  Rows sampled for the empirical comparison. Default 20000.

- variables:

  Optional subset of `local$variables`. The Gaussians are reduced to it
  by taking the matching entries of the means and covariances, which
  gives the exact marginal Gaussian.

- seed:

  Seed for that sample, restored on exit. `NULL` (default) uses the
  current RNG stream.

## Value

A `dist` over the local types, with type names as labels.
