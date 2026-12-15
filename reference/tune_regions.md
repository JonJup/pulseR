# Tune SKATER-CON Hyperparameters

Searches over up to four hyper-parameters (`regions_per_partition`,
`weight_exponent`, `N_tree` and `final_regions`) to find the combination
optimizing a clustering-validity criterion, operating on a pre-computed
`"pulse_trees"` object. Any argument supplied as a length-1 vector is
held fixed; any argument supplied as a vector of length \> 1 becomes a
search axis.

## Usage

``` r
tune_regions(
  graph,
  trees,
  N_tree,
  regions_per_partition = NULL,
  final_regions,
  weight_exponent = 4,
  tuning_metric = c("borda", "ch_fit", "r2_fit", "stability", "silhouette_ca",
    "expected_vi"),
  tuning_strategy = c("grid", "sequential", "iterative"),
  stability_B = 10,
  voters = c("CH_FIT", "STAB"),
  prior_strength = 0,
  prior_typology = NULL,
  max_iter = 10,
  size_influence = 0,
  cut_rule = c("ssd", "propensity"),
  refine_boundary = TRUE,
  min_size = 5,
  max_configs = 64L,
  large_n_threshold = 20000,
  sample_size = 5000,
  n_cores = 1,
  env = NULL,
  env_id = NULL,
  seed = NULL,
  stability_seed = seed,
  verbose = TRUE
)

# S3 method for class 'pulse_regions_tuning'
print(x, ...)
```

## Arguments

- graph:

  The parent `igraph` object the trees were sampled from.

- trees:

  A `"pulse_trees"` object from
  [`sample_spanning_trees`](https://jonjup.github.io/pulseR/reference/sample_spanning_trees.md).

- N_tree:

  Integer or integer vector (each \\\ge 2\\ and \\\le\\
  `trees$n_trees`). Candidate ensemble size(s).

- regions_per_partition:

  Integer or integer vector (each \\\ge 2\\). Candidate number(s) of
  intermediate regions per cut-set. Default 3 times the number of final
  regions.

- final_regions:

  Integer or integer vector (each \\\ge 2\\). Candidate number(s) of
  final consensus clusters *k*.

- weight_exponent:

  Numeric or numeric vector (each \\\ge 0\\). Candidate cut-probability
  exponent(s) \\\gamma\\. Default 4.

- tuning_metric:

  Character. Selection criterion, higher is better: `"borda"` (default;
  mean rank over `voters`), `"ch_fit"` (`CH_FIT`, pseudo-F of the hard
  labels on `env`), `"r2_fit"` (`R2_FIT`), `"stability"` (`STAB`),
  `"silhouette_ca"` (`SIL_CA`, co-association silhouette) or
  `"expected_vi"` (minus `EVI`, mean variation of information between
  ensemble columns and the consensus).

- tuning_strategy:

  Character. `"grid"` (default), `"sequential"`, or `"iterative"`. See
  Details.

- stability_B:

  Integer. Random splits for `STAB` (see Validity indices). Each split
  costs two consensus runs at half the ensemble size. 0 skips it.
  Default 10.

- voters:

  Character. Validity columns that vote in the Borda aggregate
  (`tuning_metric = "borda"`). Default `c("CH_FIT", "STAB")`. Check
  `STAB` against
  [`compute_null_baseline`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
  before relying on it.

- prior_strength:

  Non-negative numeric scalar \\\lambda\\. Lowers the log cutting
  propensity of within-prior edges by \\\lambda\\ standard deviations of
  the environmental term \\\gamma \log w\\, computed per tree: the same
  unit as `size_influence`, so a value means the same on any graph.
  \\\lambda = 0\\ (default) ignores the prior; \\\lambda = 1\\ makes a
  within-prior edge as hard to cut as an edge one standard deviation
  lighter on the log scale. If that spread is zero
  (`weight_exponent = 0` or constant weights), one unit halves the
  propensity instead, with a warning.

- prior_typology:

  Optional. Vertex attribute name or label vector; used only by the
  `prior_strength = Inf` short-circuit.

- max_iter:

  Integer. Maximum passes for `"iterative"`. Default 10.

- size_influence:

  Non-negative numeric, passed to
  [`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md).
  Not a tuning axis. Default 0.

- cut_rule, refine_boundary, min_size:

  Cut rule, boundary refinement and smallest piece, as in
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md).
  Fixed for the whole search; every configuration is scored on the
  refined partition when `refine_boundary = TRUE`, so the score belongs
  to the returned regions.

- max_configs:

  Integer or `Inf`. Guard against an accidentally enormous search: the
  call fails before any work if the number of distinct ensemble pairs
  exceeds this. Default 64.

- large_n_threshold:

  Integer. Above this number of vertices, salso runs on `sample_size`
  units and the rest are assigned and refined. Default 20000.

- sample_size:

  Integer. Units passed to salso above `large_n_threshold`. Default
  5000.

- n_cores:

  Integer. Cores passed to
  [`salso::salso()`](https://rdrr.io/pkg/salso/man/salso.html). Default
  1.

- env:

  Optional data frame or matrix, one row per vertex of `graph`, for the
  validity indices `CH_FIT` and `R2_FIT`. `NULL` (default) uses the
  matrix stored on `graph` (graph attribute `env`, set by
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
  or [`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md)),
  so the indices are computed in the space of the edge weights. A
  supplied `env` is used as given: non-numeric columns and columns named
  `true_*` are dropped and nothing is scaled. Columns that look like IDs
  trigger a warning. It does not replace the stored matrix that
  `cut_rule = "ssd"` and `refine_boundary = TRUE` read.

- env_id:

  Character vector of columns in `env` to exclude, for example numeric
  ID columns. Default `NULL`.

- seed:

  Optional integer seed; the caller's RNG state is restored on exit.

- stability_seed:

  Optional integer. Seeds the subsampling inside the `STAB` index,
  identically for every configuration, so configurations are compared on
  the same column splits. Defaults to `seed`.

- verbose:

  Logical. Default `TRUE`.

- x:

  An object of class `"pulse_regions_tuning"`.

- ...:

  Unused.

## Value

An object of class `"pulse_regions_tuning"`: a list with `best_result`
(a `"pulse_consensus"` object), `best_config` (one-row data frame of the
winning values on all four axes), the individual slots
`best_regions_per_partition`, `best_final_regions`,
`best_weight_exponent`, `best_N_tree`, plus `best_score`, `tuning_log`
(one row per configuration, with all four axis columns and all CVI
columns), `candidates`, `active_axes`, `n_ensembles_built`,
`tuning_metric`, `voters`, `tuning_strategy`, `prior_strength` and
`ensemble` (the winner's \\N \times N\_{tree}\\ label matrix). `n_tied`
counts configurations sharing the best score; `tie_broken_by` is
`"none"`, `"zsum"` or `"rule"`; `runner_up` is the best other row of
`tuning_log`, and `tie_rule` states how ties are broken (see Details).
When `prior_strength = Inf`, the object has the same class and slots,
with the prior as `best_result` (one-hot `memberships`, `hard_labels`,
`coverage`) and no `tuning_log`.

`print.pulse_regions_tuning` returns `x` invisibly.

## Cost structure

Only `final_regions` is cheap to vary: it reuses the cached ensemble
membership matrix. `N_tree` is nearly free, because an ensemble of
`N_tree` trees is an exact column-subset of an ensemble of more trees
drawn from the same `trees` object; the tuner therefore builds each
ensemble once at `max(N_tree)` and slices columns. The remaining two
axes each require a fresh pass of
[`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md),
so the number of distinct `(regions_per_partition, weight_exponent)`
pairs is the real cost driver, not the number of grid cells.

Because ensembles are built at `max(N_tree)` regardless of the
incumbent, supplying a vector `N_tree` raises the cost of *every*
ensemble build. This buys determinism (results do not depend on the
order in which configurations happen to be visited) and paired
comparisons across `N_tree` (all ensemble sizes share the same trees and
the same cut realizations). When `N_tree` is scalar there is no penalty.

## Caching

A single-slot cache holds one ensemble matrix at a time, and evaluation
is ordered so that configurations sharing an ensemble are visited
consecutively. A keyed cache over a four-way grid would hold one N x
N_tree integer matrix per ensemble pair, which at N = 10^5 or more is
tens of gigabytes. Peak memory here is one full matrix plus at most one
column slice.

## Search strategies

`"grid"` evaluates the full factorial. `"sequential"` runs one
coordinate-descent pass over the active axes in the order
`regions_per_partition`, `weight_exponent`, `N_tree`, `final_regions`,
starting from the median candidate on each axis. `"iterative"` repeats
that pass until the incumbent configuration stops moving or `max_iter`
is reached.

## Ties

Several configurations can share the best score, most often under Borda,
whose scores are mean ranks: with two voters, a configuration ranked (1,
3) ties with one ranked (3, 1) and one ranked (2, 2). Under Borda, tied
configurations are separated by the mean z-score of the same voters
(`tuning_log$score_tb`; each voter standardized over all evaluated
configurations, `CH_FIT` on the log scale), so the size of a difference
decides, not only its sign. The z-score never overrides a rank
difference. Configurations still tied, and ties under the other metrics,
go to the fewest `final_regions`, then the fewest
`regions_per_partition`, then the smallest `weight_exponent`, then the
largest `N_tree`. `n_tied` counts configurations tied on the score and
`tie_broken_by` says what decided (`"none"`, `"zsum"` or `"rule"`).

## Caveat on the ensemble-size axis

Most validity indices drift monotonically with `N_tree` (Monte Carlo
noise falls and co-association resolution rises as 1 / N_tree) rather
than showing an interior optimum, so a CVI-selected `N_tree` will
typically just be the largest candidate. Choose it by convergence, not
by tuning.

## Validity indices

`CH_FIT` and `R2_FIT`: pseudo-F and \\R^2\\ of the hard labels on `env`.
By default `env` is the matrix the edge weights were computed from, so
these are internal fit indices: they measure how well the regions
summarize the space the trees were cut in, not agreement with
independent data. Every column adds to the sums of squares, so \\p\\
near-duplicate predictors carry about \\p\\ times the weight of one
independent predictor; see
[`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md).
`STAB`: split-half ensemble agreement. The ensemble columns are split at
random into two disjoint halves, the consensus is computed at the same
`final_regions` on each half, and the ARI between the two partitions is
averaged over `stability_B` splits. The halves share no trees and no
cuts, so `STAB` asks whether new trees and cuts would give the same
regions. Each half has half the columns, so the value is conservative
for the full ensemble, and it rises with `N_tree`. `SIL_CA`, `CERT`,
`EVI` and `PAC` are computed from the ensemble itself and are reported,
not used by the default Borda vote.
