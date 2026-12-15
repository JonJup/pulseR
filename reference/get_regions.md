# Delineate fuzzy contiguous regions (Level 1, one-call wrapper)

Samples spanning trees, cuts them into an ensemble of contiguous
partitions, and summarizes the ensemble as `final_regions` consensus
regions with composition memberships \\\Pi\\. If any of
`regions_per_partition`, `weight_exponent`, `N_tree` or `final_regions`
has more than one value, the configuration is chosen by
[`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md);
otherwise one ensemble and one consensus are computed.

## Usage

``` r
get_regions(
  graph,
  env = NULL,
  env_id = NULL,
  regions_per_partition = NULL,
  final_regions,
  N_tree,
  weight_exponent = 4,
  size_influence = 0,
  cut_rule = c("ssd", "propensity"),
  refine_boundary = TRUE,
  min_size = 5,
  prior_typology = NULL,
  prior_strength = 0,
  target_edge_turnover = 0.1,
  tuning_strategy = c("grid", "sequential", "iterative"),
  tuning_metric = c("borda", "ch_fit", "r2_fit", "stability", "silhouette_ca",
    "expected_vi"),
  stability_B = 10,
  large_n_threshold = 20000,
  sample_size = 5000,
  n_cores = 1,
  trees = NULL,
  max_iter = 10,
  verbose = TRUE,
  seed = NULL
)

# S3 method for class 'pulse_regions'
print(x, ...)
```

## Arguments

- graph:

  A weighted `igraph` object, usually from
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md).
  Edges must carry a numeric `weight` attribute (finite, non-negative).

- env:

  Optional data frame or matrix, one row per vertex of `graph` in vertex
  order, for the validity indices `CH_FIT` and `R2_FIT` during tuning.
  `NULL` (default) uses the matrix stored on `graph` by
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
  or [`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md),
  so the indices are computed in the space of the edge weights. A
  supplied `env` is used as given: non-numeric columns and columns named
  `true_*` are dropped and nothing is scaled. It does not replace the
  stored matrix that `cut_rule = "ssd"` and `refine_boundary = TRUE`
  read.

- env_id:

  Character vector of columns in `env` to exclude from the validity
  indices, for example numeric ID columns. Default `NULL`.

- regions_per_partition:

  Integer, or integer vector of candidates. Number of contiguous pieces
  each spanning tree is cut into. Default 3 times the number of final
  regions.

- final_regions:

  Integer, or integer vector of candidates. Number of consensus regions
  \\k\\.

- N_tree:

  Integer, or integer vector of candidates. Number of spanning trees,
  one partition each. Trees are sampled once at `max(N_tree)`.

- weight_exponent:

  Non-negative numeric scalar \\\gamma\\, an inverse temperature. It
  multiplies the whole log cut propensity. The size term and the prior
  shift are both expressed in \\u = \mathrm{sd}(\gamma \log w)\\, so for
  \\\gamma \> 0\\ \$\$\log \pi_e = \gamma \left\[\log \tilde w_e +
  \texttt{size\\influence} \tfrac{\sigma}{\sigma_s} \log s_e - \lambda
  \sigma \\ 1\[e \in \text{prior}\]\right\], \quad \sigma =
  \mathrm{sd}(\log \tilde w).\$\$ `size_influence` and `prior_strength`
  decide which edges are preferred. \\\gamma\\ decides how strongly that
  preference is followed. \\\gamma \to 0\\ approaches uniform cuts, and
  \\\gamma \to \infty\\ approaches deterministic removal of the
  top-scoring edges. Those are the heaviest edges only when
  `size_influence = 0` and `prior_strength = 0`. Raising \\\gamma\\ does
  not shift emphasis from size to environment. At \\\gamma = 0\\ cuts
  are uniform and `size_influence` is ignored. `prior_strength` falls
  back to one halving per unit.

- size_influence:

  Non-negative numeric. Spread of the size-balance term \\\log(n_c (N -
  n_c) / N)\\ relative to the spread of the environmental term \\\gamma
  \log w\\, per tree. The default (0) ignores piece size.

- cut_rule:

  `"propensity"` or `"ssd"` (default): how each tree is cut. See
  [`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md).
  `"ssd"` needs the environment matrix stored on `graph`; for edge
  weights from another source, see
  [`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md).

- refine_boundary:

  Logical. Contiguity-preserving boundary refinement after consensus.
  Default `TRUE`. See
  [`compute_consensus`](https://jonjup.github.io/pulseR/reference/compute_consensus.md).
  Needs the environment matrix stored on `graph`, as `"ssd"` does. Both
  are checked before any sampling.

- min_size:

  Integer \\\ge 1\\. Smallest piece the `"ssd"` rule may cut off, and
  smallest region the boundary refinement may leave. Default 5.

- prior_typology:

  Optional. Vertex attribute name (single character) or vector of length
  `vcount(graph)` giving a prior region label at each vertex. `NA` means
  no prior at that vertex. Default `NULL`.

- prior_strength:

  Non-negative numeric scalar \\\lambda\\. Lowers the log cutting
  propensity of within-prior edges by \\\lambda\\ standard deviations of
  the environmental term \\\gamma \log w\\, computed per tree: the same
  unit as `size_influence`. \\\lambda = 0\\ (default) ignores the prior;
  `Inf` returns the prior itself as one-hot memberships. If that spread
  is zero (`weight_exponent = 0` or constant weights), one unit halves
  the propensity instead, with a warning.

- target_edge_turnover:

  Numeric in \\\[0, 1)\\. Average share of the unperturbed minimum
  spanning tree's edges replaced in each sampled tree. Default 0.1.

- tuning_strategy:

  Character. One of `"grid"` (default), `"sequential"`, `"iterative"`.
  See
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md).

- tuning_metric:

  Character. One of `"borda"` (default), `"ch_fit"`, `"r2_fit"`,
  `"stability"`, `"silhouette_ca"`, `"expected_vi"`. See
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md).

- stability_B:

  Integer. Random splits for the `STAB` index (split-half ensemble
  agreement, see
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md))
  during tuning. 0 skips it. Default 10.

- large_n_threshold:

  Integer. Above this number of vertices, salso runs on a sample of
  units and the rest are assigned and refined. Default 20000. See
  [`compute_consensus`](https://jonjup.github.io/pulseR/reference/compute_consensus.md).

- sample_size:

  As in
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md).

- n_cores:

  Integer. Cores passed to
  [`salso::salso()`](https://rdrr.io/pkg/salso/man/salso.html). Default
  1.

- trees:

  Optional `"pulse_trees"` object from
  [`sample_spanning_trees`](https://jonjup.github.io/pulseR/reference/sample_spanning_trees.md).
  If supplied, no trees are sampled and `prior_typology` and
  `target_edge_turnover` are ignored.

- max_iter:

  Integer. Maximum passes for the `"iterative"` strategy. Default 10.

- verbose:

  Logical. Default `TRUE`.

- seed:

  Optional integer seed. One stream drives the whole call; the caller's
  RNG state is restored on exit.

- x:

  An object of class `"pulse_regions"`.

- ...:

  Unused.

## Value

An object of class `"pulse_regions"`, a list with

- `memberships`:

  \\N \times k\\ matrix \\\Pi\\. Rows sum to 1; filled from graph
  neighbors (see compute_consensus() Details); all-zero for uncovered
  units when `prior_strength = Inf`.

- `entropy`:

  Row entropy of `memberships`.

- `hard_labels`:

  Integer vector of consensus labels.

- `k`:

  Number of regions.

- `config`:

  One-row data frame: `regions_per_partition`, `weight_exponent`,
  `N_tree`, `final_regions`, `cut_rule`, `refine_boundary`, `min_size`.

- `tuned`:

  Logical. `TRUE` if
  [`tune_regions()`](https://jonjup.github.io/pulseR/reference/tune_regions.md)
  ran.

- `score`, `tuning_metric`, `tuning_strategy`:

  Tuning result; `NA` when not tuned.

- `tuning_log`, `candidates`, `n_ensembles_built`:

  Search provenance; `NULL` or `NA` when not tuned.

- `prior_strength`:

  \\\lambda\\ as applied.

- `coverage`:

  Logical per unit when `prior_strength = Inf`, else `NULL`.

- `fit`:

  The `"pulse_consensus"` object from
  [`compute_consensus`](https://jonjup.github.io/pulseR/reference/compute_consensus.md),
  with certainty, margin, cohesion, loss terms and diagnostics; `NULL`
  when `prior_strength = Inf`.

- `trees`:

  The `"pulse_trees"` object used.

- `ensemble`:

  The \\N \times N\_{tree}\\ label matrix.

- `p0`, `n_eff`:

  Mean chance co-association of the ensemble and \\1 / p_0\\.

`print.pulse_regions` returns `x` invisibly.

## See also

[`sample_spanning_trees`](https://jonjup.github.io/pulseR/reference/sample_spanning_trees.md),
[`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md),
[`compute_consensus`](https://jonjup.github.io/pulseR/reference/compute_consensus.md),
[`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md),
[`suggest_regions`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
to choose `final_regions`.

## Examples

``` r
g <- build_network(pulse_grid, verbose = FALSE)
g <- add_edge_weight(g, id_col = "ID", variables = c("temp", "prec"),
                     verbose = FALSE)

# One configuration: no tuning, runs in seconds
res <- get_regions(g, final_regions = 3, N_tree = 30, seed = 1,
                   verbose = FALSE)
res
#> <pulse_regions>  300 units x 3 regions | single configuration
#>   regions_per_partition = 9 | weight_exponent = 4 | N_tree = 30
#>   cut_rule = ssd | refine_boundary = TRUE | min_size = 5
#>   mean normalised entropy = 0.041 | prior_strength = 0
# pulse_grid has three planted regions; compare with the fit
table(fitted = res$hard_labels, planted = pulse_grid$true_region)
#>       planted
#> fitted  1  2  3
#>      1 84  0  0
#>      2  0 42 21
#>      3 21 48 84

# \donttest{
# Candidate vectors trigger tuning; best configuration chosen by Borda count
tuned <- get_regions(g, final_regions = 2:4, N_tree = 30, stability_B = 3,
                     seed = 1, verbose = FALSE)
tuned$hard_labels |> table()
#> 
#>  1  2  3  4 
#> 84 63 84 69 
# }
```
