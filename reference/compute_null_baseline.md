# Spatial null baseline for the Level 1 validity criteria

Randomizes `env` by random sign flips of its Moran eigenvector
coefficients (spectral randomization; Wagner and Dray 2015). This keeps
column means, variances, covariances and each column's Moran's I, and
removes the arrangement. Every edge weight is then recomputed as the
Euclidean distance between the randomized rows of its two end units, and
the Level 1 pipeline (spanning trees, ensemble, consensus, validity
criteria) is rerun at one ensemble configuration and every requested
`final_regions`. Each replicate shows what the criteria report for data
that are as spatially smooth as `env`, with its spatial patterns placed
at random.

## Usage

``` r
compute_null_baseline(
  graph,
  env = NULL,
  env_id = NULL,
  final_regions,
  regions_per_partition = NULL,
  N_tree,
  weight_exponent = 4,
  size_influence = 0,
  target_edge_turnover = 0.1,
  cut_rule = c("ssd", "propensity"),
  refine_boundary = TRUE,
  min_size = 5,
  B = 19,
  stability_B = 10,
  stability_k = NULL,
  observed = NULL,
  max_fail_share = 0.2,
  spectral_max = 5000,
  large_n_threshold = 20000,
  sample_size = 5000,
  n_cores = 1,
  seed = NULL,
  verbose = TRUE
)

# S3 method for class 'pulse_null'
print(x, ...)
```

## Arguments

- graph, env, env_id:

  As in
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md).
  `env` must reproduce the edge weights (see Details); `NULL` (default)
  uses the matrix stored on `graph`.

- final_regions:

  Integer vector of k values; all are evaluated on each null ensemble.
  Each k adds one consensus fit per replicate, and \\2 \times\\
  `stability_B` more if it is in `stability_k`.

- regions_per_partition, N_tree, weight_exponent:

  Single values: the ensemble configuration under test (e.g.
  `tune_regions()$best_config`).

- size_influence, target_edge_turnover, cut_rule, refine_boundary,
  min_size:

  As in
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md);
  use the values of the observed run.

- B:

  Integer. Null replicates. Default 19.

- stability_B:

  Integer. Random splits for `STAB`; use the value of the observed run.

- stability_k:

  Integer vector: the k values at which `STAB` is computed for the null.
  STAB costs \\2 \times\\ `stability_B` consensus fits per k and
  replicate, most of the run time. `NULL` (default): the k values with
  an observed `STAB` in `observed` (for a `"pulse_regions"` object, its
  k), or all `final_regions` when `observed` is `NULL`. At other k,
  `STAB` is `NA` in `null` and its summary row is `NA`.

- observed:

  Optional `"pulse_regions"` or `"pulse_regions_tuning"` object, or a
  data frame with `final_regions` and validity columns (e.g. a
  `tuning_log`). Rows are matched on the ensemble configuration when
  those columns exist. A `"pulse_regions"` object is rescored on
  `graph`, so its `STAB` halves get the same contiguity repair as the
  null replicate.

- max_fail_share:

  Number in \\\[0, 1\]\\. Largest share of the `B` replicates that may
  fail at any one k (see Failed replicates). Default 0.2.

- spectral_max:

  Largest number of units for the dense eigen decomposition. Default
  5000 (about 200 MB).

- large_n_threshold, sample_size, n_cores:

  As in
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md).

- seed:

  Optional integer seed; the caller's RNG state is restored.

- verbose:

  Logical.

- x:

  An object of class `"pulse_null"`.

- ...:

  Unused.

## Value

An object of class `"pulse_null"`: `null` (one row per replicate and k,
with `failed` and the configuration-error message in `error`), `summary`
(one row per k and criterion: observed, null mean, null 95% bound in the
"better" direction, `excess` = observed minus null mean with the sign
set so positive is better than the null, the empirical `p` and `p_drop`,
`n_null`, `n_fail`, `fail_share`), `config`, and `B`. `settings` holds
`cut_rule`, `refine_boundary`, `min_size`, `stability_k`,
`max_fail_share` and the reused `eta`.

`print.pulse_null` returns `x` invisibly.

## Details

Edge weights are recomputed as Euclidean distance on `env` plus the
bridge penalty stored on `graph` (`bridge`, `bridge_dist`,
`bridge_scale`), the same function
[`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
uses. This tests environmental signal only if `env` is the matrix the
observed weights were computed from, so the function first recomputes
the weights from the unrandomized `env` and stops unless they correlate
with `E(graph)$weight` above 0.999. The default `env = NULL` uses the
matrix
[`add_edge_weight()`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
stored on `graph`, which always passes. Spectral randomization leaves
column means and standard deviations unchanged, so no rescaling is
needed. A prior typology is not used in the null. With `B` replicates
the smallest attainable p-value is \\1 / (B + 1)\\; `B = 19` is the
minimum for a 5% test.

The tree noise multiplier \\\eta\\ is calibrated to
`target_edge_turnover` on the first replicate and reused for the others.
Replicates are exchangeable draws from the same spectral null, so one
calibration serves all of them; the noise scale itself is still each
replicate's own weight MAD. The value is returned in `settings$eta`.

## Failed replicates

A replicate fails at a given k only when its consensus raises a
configuration error (class `pulseR_config_error`: the null ensemble
cannot support k regions). Any other error stops the call, with the
replicate and k added to the message, because it signals a bug or bad
input rather than a property of the null.

Failures are reported per k as `n_fail` and `fail_share`, and enter two
p-values:

- `p`:

  Failures counted as at least as good as observed: \\(1 + n\_{\ge} +
  n\_{fail}) / (n\_{null} + n\_{fail} + 1)\\. Never smaller than the
  p-value with every failure resolved; use this one.

- `p_drop`:

  Failures dropped: \\(1 + n\_{\ge}) / (n\_{null} + 1)\\, the test
  conditional on the null fitting at k.

The two agree when no replicate fails. If the share of failed replicates
at any k is certain to exceed `max_fail_share`, the call stops at that
replicate instead of finishing: lower that k, raise
`regions_per_partition`, or drop k from `final_regions`.

## What a significant result means

The null keeps the spatial scales of `env` but places its patterns at
random. A significant result therefore means non-random spatial
structure: discrete regions, but also a smooth gradient. A gradient that
runs in one direction across the study area is fitted better by
contiguous regions than its randomized versions are, so `CH_FIT` can
reject the null for a gradient without discrete regions. In simulations
it did so for every such landscape, while it stayed at or below the
nominal rate on landscapes without spatial structure. `STAB` was not
misled by gradients, but had almost no power against weak regions. Read
a significant `CH_FIT` together with a map of the regions: bands that
follow one direction suggest a gradient rather than regions.
