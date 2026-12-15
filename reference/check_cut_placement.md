# Check whether cut placement follows the environment (propensity rule)

For a sweep of `size_influence`, cuts every tree as the ensemble does
and records where the cuts land: how heavy the cut edges are relative to
the other edges of the same tree, and how large the smaller piece is.
Answers whether the size factor leaves room for environmental contrast
to decide where a tree is cut, or whether the environment enters mainly
through the tree shape.

## Usage

``` r
check_cut_placement(
  trees,
  regions_per_partition,
  size_influence = c(0, 0.5, 1, 2, 4),
  weight_exponent = 4,
  prior_strength = 0,
  N_tree = NULL,
  seed = NULL
)

# S3 method for class 'pulse_cut_placement'
print(x, ...)
```

## Arguments

- trees:

  A `"pulse_trees"` object.

- regions_per_partition:

  Integer \\R \ge 2\\.

- size_influence:

  Numeric vector of settings to compare. 0 is always added (it is the
  ceiling reference).

- weight_exponent:

  Numeric vector of \\\gamma\\ values to compare ( inverse temperature;
  see compute_ensemble). Default 4.

- prior_strength:

  \\\lambda\\, as in
  [`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md).

- N_tree:

  Number of trees to use. Default `min(100, n_trees)`.

- seed:

  Optional integer; the caller's RNG state is restored.

- x:

  An object of class `"pulse_cut_placement"`.

- ...:

  Unused.

## Value

Object of class `"pulse_cut_placement"`: `summary` (one row per setting:
`above_median` share of cuts on edges heavier than the tree median,
`mean_pct`, `env_retained`, `singleton_share` share of cuts that split
off one unit, `median_small_piece`), `cuts` (one row per cut: setting,
tree, percentile, small-piece size) and `config`.

`print.pulse_cut_placement` returns `x` invisibly.

## Details

Only `cut_rule = "propensity"` is simulated. The default
`cut_rule = "ssd"` cuts one edge at a time on the Ward gain of
`graph_attr(graph, "env")`, not on edge weights, and that gain already
contains a size term, so the floor and ceiling below do not apply to it.
For an SSD ensemble use
[`check_cut_frequency`](https://jonjup.github.io/pulseR/reference/check_cut_frequency.md)
with a `weight_exponent = 0` reference ensemble.

Each cut edge gets its within-tree weight percentile (mid-ranks, 0 to
1). Two reference rows anchor the scale: `"random"` (uniform cuts, the
floor) and `size_influence = 0` (environment only, the ceiling).
`env_retained` is the mean percentile at each setting, rescaled so the
floor is 0 and the ceiling is 1: the share of the environment-only
preference for heavy edges that survives the size factor.

All settings reuse the same exponential draws per tree (common random
numbers), so differences between rows are due to `size_influence`, not
to sampling noise.

Only cutting is simulated; pieces are not labeled. Cost is `N_tree` x
`length(size_influence)` partial sorts of \\N - 1\\ keys plus one
subtree-size pass per tree: seconds on 10^4 units, about a minute per
100 trees on 2.7 x 10^5.
