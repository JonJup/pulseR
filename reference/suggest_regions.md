# Suggest the number of Level 1 regions

Opt-in helper for choosing `final_regions`. It does not replace a
user-chosen \\k\\: it reports how well each candidate \\k\\ is
supported, a plausible set, and one suggestion per rule. Fit the chosen
\\k\\ with
[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)
afterwards.

## Usage

``` r
suggest_regions(
  graph,
  k_range,
  N_tree = 200,
  regions_per_partition = NULL,
  k_base = NULL,
  B = 19,
  coarse = NULL,
  rule = c("gap_global", "merge", "slope", "composite", "stab_norm"),
  alpha = 0.05,
  stability_B = 5,
  null_stability_B = 0,
  n_random = 100,
  weight_exponent = 4,
  size_influence = 0,
  cut_rule = c("ssd", "propensity"),
  refine_base = TRUE,
  min_size = 5,
  target_edge_turnover = 0.1,
  trees = NULL,
  n_boot = 200,
  spectral_max = 5000,
  large_n_threshold = 20000,
  sample_size = 5000,
  n_cores = 1,
  seed = NULL,
  verbose = TRUE
)

# S3 method for class 'pulse_k_suggestion'
print(x, ...)
```

## Arguments

- graph:

  Weighted `igraph` from
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
  (or with
  [`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md));
  the environment matrix must be stored.

- k_range:

  Contiguous integer range of candidate \\k\\, e.g. `2:12`. \\k = 1\\
  may be included (no regions).

- N_tree, weight_exponent, size_influence, cut_rule, min_size,
  target_edge_turnover:

  As in
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md).

- regions_per_partition:

  Fixed ensemble resolution. Default `3 * max(k_range)`.

- k_base:

  Regions of the base consensus, the top of the path. Default
  `2 * max(k_range)`; must exceed `max(k_range)`.

- B:

  Null replicates. Default 19 (smallest p-value 0.05). 0 skips the null;
  `gap_global`, `gap`, `merge` and `stab_norm` are then `NA`.

- coarse:

  `NULL` (default: full pipeline up to `spectral_max` units, 500
  superpixels above) or the number of superpixels, between `k_base` and
  `min(N, spectral_max)`.

- rule:

  Rule behind `$k` and `$set`: `"gap_global"` (default), `"merge"`,
  `"slope"`, `"composite"` or `"stab_norm"`.

- alpha:

  Level for `merge` and `stab_norm`. Default 0.05.

- stability_B:

  Split-half repeats for the observed path stability (used by
  `composite` and `stab_norm`). Each costs two base consensus fits.
  Default 5; 0 skips. Ignored with `coarse`.

- null_stability_B:

  The same for every null replicate; needed by `stab_norm`. Default 0.

- n_random:

  Random contiguous partitions per \\k\\ for `composite`. Default 100.

- refine_base:

  Logical. Boundary refinement of the base partition. Default `TRUE`.

- trees:

  Optional `"pulse_trees"` object, e.g. `$trees` of a
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)
  fit, to reuse its trees.

- n_boot:

  Bootstrap resamples for the support columns. Default 200.

- spectral_max:

  Largest number of nodes (units, or superpixels with `coarse`) for the
  dense eigendecomposition of the null. Default 5000 (about 200 MB).

- large_n_threshold, sample_size, n_cores:

  As in
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md).

- seed:

  Optional integer; the caller's RNG state is restored.

- verbose:

  Logical.

- x:

  A `"pulse_k_suggestion"` object.

- ...:

  Unused.

## Value

An object of class `"pulse_k_suggestion"`:

- `k`:

  Suggested \\k\\ of `rule`.

- `set`:

  Plausible set of `rule`. gap_global: the \\k\\ within one standard
  error of the largest gap (`support$in_gap_set`); merge: `k` up to the
  largest \\k\\ with \\p_k \le \alpha\\; slope: the \\k\\ chosen for
  \\\kappa \in \[1.5, 2.5\] \kappa\_{min}\\; composite: 1-SE set;
  stab_norm: every \\k\\ passing the test. The set reflects Monte Carlo
  uncertainty of the null, not sampling uncertainty of the data, and is
  not a confidence set.

- `rules`:

  Named integer vector: the suggestion of every rule (`gap`,
  `gap_first`, `gap_global`, `merge`, `slope`, `slope_ddse`,
  `composite`, `stab_norm`).

- `support`:

  One row per \\k\\ in `k_range`: `W`, `gap`, `gap_se`, `gap_support`
  (bootstrap share of null resamples for which the `gap` rule selects
  \\k\\), `in_gap_set`, `merge_cost`, `merge_z`, `merge_p`, `ch`,
  `stab`, `z_ch`, `z_stab`, `composite`, `composite_se`,
  `composite_support`, `stab_null_z`, `vi_next` (VI in bits between the
  path partitions at \\k\\ and \\k + 1\\).

- `path`:

  Base labels and merge sequence; partitions at any \\k\\ with
  `pulseR:::.path_labels(x$path, k)`.

- `null`:

  `W` and `h`: \\B \times\\ `k_base` matrices of the null paths; `stab`;
  `n_fail`.

- `random`:

  Random-partition calibration draws.

- `settings`, `timing`:

  Call settings; seconds per stage.

`print.pulse_k_suggestion` returns `x` invisibly.

## Details

**Experimental.** The default rule was selected and checked on simulated
landscapes (N = 1000 units, 6 true regions, one selection seed and one
held-out seed). There it was exact or within one region in most runs at
moderate to strong signal. Under weak signal it tends to suggest too few
regions, and with a smooth gradient on top of the regions too many. Read
the `$support` table, not only `$k`.

## Fixed resolution

One ensemble is built at `regions_per_partition` (default
`3 * max(k_range)`) and summarized once at `k_base` regions (default
`2 * max(k_range)`). Smaller \\k\\ come from merging adjacent base
regions with the smallest Ward cost \\n_r n_s / (n_r + n_s) \|\|\bar
x_r - \bar x_s\|\|^2\\, so the partitions are nested and \\W\_{k-1} =
W_k + h_k\\, with \\W_k\\ the within-region sum of squares of
`graph_attr(graph, "env")` and \\h_k\\ the cost of the merge from \\k\\
to \\k - 1\\. Every candidate \\k\\ is therefore scored on the same
ensemble. Path partitions are not boundary-refined below `k_base`; they
are for choosing \\k\\, not for mapping.

## Null model

Each null replicate randomizes the environment matrix by spectral
randomization (Wagner and Dray 2015): every column is expanded on the
Moran eigenvectors of the graph, and the coefficients get random signs,
the same signs for every column. This keeps each column's mean, variance
and Moran's I, and the covariances between columns, but removes the
arrangement. The replicate then reruns the same pipeline (trees,
ensemble, base consensus, path). A smooth gradient is not fully part of
the null: the replicates keep its spatial scales but not its single
direction, and contiguous regions fit a one-directional gradient better
than a random field of the same scales. In simulations where a smooth
gradient lay on top of real regions, the `gap_global` rule suggested
about half a region too many. Read the suggestion together with a map of
the path partitions: regions that form parallel bands point to a
gradient. A row permutation would destroy all spatial autocorrelation,
and on data with spatially structured within-region variation it favors
the largest candidate \\k\\. The randomization needs a dense
eigendecomposition, so it runs on at most `spectral_max` units (see
Large N).

## Rules

All rules use \\\ell_k = \log(W_k / W_1)\\ on the observed path and
\\\ell^\*\_{k,b}\\ on null path \\b\\. \\W_1\\ is the same in every null
replicate, because the spectral null keeps the variances.

- `gap_global` (default):

  \\\mathrm{Gap}(k) = \bar\ell^\*\_k - \ell_k\\, \\s_k =
  \mathrm{sd}^\*\_k \sqrt{1 + 1/B}\\. The suggestion is the smallest
  \\k\\ with \\\mathrm{Gap}(k) \ge \max_j \mathrm{Gap}(j) - s\_{j^\*}\\,
  \\j^\*\\ the argmax (`cluster::maxSE(method = "globalSEmax")`). Its
  set is all \\k\\ meeting that condition. `$rules` also reports `gap`
  (`"Tibs2001SEmax"`: the smallest \\k\\ with \\\mathrm{Gap}(k) \ge
  \mathrm{Gap}(k+1) - s\_{k+1}\\) and `gap_first` (`"firstSEmax"`).

- `merge`:

  \\p_k = (1 + \\\\b : h^\*\_{k,b} \ge h_k\\) / (B + 1)\\. Splits are
  tested in the fixed order \\k = 2, 3, \dots\\; the suggestion is the
  last \\k\\ before the first \\p_k \> \alpha\\. A fixed-sequence test
  controls the family-wise error at \\\alpha\\ without adjustment. With
  \\B = 19\\ the smallest \\p\\ is 0.05.

- `slope`:

  Dimension jump on \\C_k = W_k / N\\ with penalty shape \\(k/N)(5 + 2
  \log(N/k))\\ (Lebarbier 2005) over the whole path \\1, \dots,\\
  `k_base`; `slope_ddse` uses
  [`capushe::DDSE`](https://rdrr.io/pkg/capushe/man/DDSE.html) when
  installed. Needs no null. The penalty shape is proven for 1-D
  segmentation only; on a graph it is a heuristic.

- `composite`:

  Within-\\k\\ calibration (Akhanli and Hennig 2020): \\\log\\ CH of the
  path partition and, when `stability_B > 0`, its split-half stability,
  each z-scored against `n_random` random contiguous \\k\\-partitions
  (graph Voronoi cells of random seeds); mean z, argmax.

- `stab_norm`:

  Path stability z-scored against the null; the largest \\k\\ with \\z
  \ge\\ `qnorm(1 - alpha)`. Needs `null_stability_B > 0`.

In simulations, `slope`, `slope_ddse` and `composite` suggested too many
regions; they are reported for comparison.

## Large N

With `coarse`, the ensemble is replaced by superpixels: one near-greedy
SSD cut of the minimum spanning tree into `coarse` pieces. The path, the
spectral null (on the superpixel graph, applied to superpixel means) and
all rules then run on the superpixel graph, which costs seconds at any
\\N\\. If `coarse = NULL` and \\N \>\\ `spectral_max`, `coarse = 500` is
set with a message. The superpixel null conditions on the
over-segmentation, so it is less conservative than the full null;
compare both on a subset before relying on it.

## References

Tibshirani, Walther and Hastie (2001) JRSS-B 63:411-423. Akhanli and
Hennig (2020) Statistics and Computing 30:1523-1544. Baudry, Maugis and
Michel (2012) Statistics and Computing 22:455-470. Lebarbier (2005)
Signal Processing 85:717-736. Wagner and Dray (2015) Methods in Ecology
and Evolution 6:1169-1178.

## See also

[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)
to fit the chosen \\k\\;
[`compute_null_baseline`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
for the same null at a fixed \\k\\.

## Examples

``` r
g <- build_network(pulse_grid, verbose = FALSE)
g <- add_edge_weight(g, id_col = "ID", variables = c("temp", "prec"),
                     verbose = FALSE)
trees <- sample_spanning_trees(g, n = 30, seed = 1, verbose = FALSE)

# Quick look without the null model (B = 0): the null-based rules are NA
s0 <- suggest_regions(g, k_range = 2:5, N_tree = 30, trees = trees,
                      B = 0, rule = "slope", stability_B = 0,
                      seed = 1, verbose = FALSE)
s0$rules
#>        gap  gap_first gap_global      merge      slope slope_ddse  composite 
#>         NA         NA         NA         NA          2          5          5 
#>  stab_norm 
#>         NA 

# \donttest{
# Default gap rule against the null. B = 9 keeps the example short, but the
# smallest possible p-value is then 0.1: use B >= 19 in real analyses.
s <- suggest_regions(g, k_range = 2:5, N_tree = 30, trees = trees,
                     B = 9, seed = 1, verbose = FALSE)
#> Warning: With B = 9 the smallest null p-value is 0.100 > alpha = 0.05, so the merge rule cannot accept any split. Use B >= 19.
s
#> <pulse_k_suggestion>  k = 4 (gap_global) | plausible set {4, 5}
#>   k_range 2..5 | base 10 regions | spectral null, B = 9 | ensemble rpp = 15
#>   rules: gap = 4 | gap_first = 4 | gap_global = 4 | merge = 2 | slope = 2 | slope_ddse = 5 | composite = 5 | stab_norm = NA 
#>  k   gap gap_se gap_support merge_p composite composite_support vi_next
#>  2 0.344  0.108       0.000     0.1      2.57              0.00   0.506
#>  3 0.541  0.100       0.000     0.4      3.79              0.00   0.483
#>  4 1.170  0.173       0.465     0.1      5.49              0.03   0.204
#>  5 1.330  0.167       0.535     0.9      6.70              0.97   0.193
#>   A suggestion, not an estimate: k may be weakly identified. Fit the
#>   chosen k with get_regions(final_regions = ).
s$support[, c("k", "gap", "gap_se", "in_gap_set")]
#>   k       gap     gap_se in_gap_set
#> 1 2 0.3439769 0.10776986      FALSE
#> 2 3 0.5410909 0.09996008      FALSE
#> 3 4 1.1723054 0.17345222       TRUE
#> 4 5 1.3306535 0.16688614       TRUE

# Fit the suggested k with the same trees
fit <- get_regions(g, final_regions = s$k, N_tree = 30, trees = trees,
                   seed = 1, verbose = FALSE)
table(fitted = fit$hard_labels, planted = pulse_grid$true_region)
#>       planted
#> fitted  1  2  3
#>      1 84  0  0
#>      2  0 42 21
#>      3  0  0 84
#>      4 21 48  0
# }
```
