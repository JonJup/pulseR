# Check whether the ensemble has enough trees (split-half convergence)

Draws two disjoint sets of `m` ensemble columns, builds a consensus from
each with
[`compute_consensus`](https://jonjup.github.io/pulseR/reference/compute_consensus.md),
and compares the two hard partitions by the adjusted Rand index (ARI).
Repeated over a ladder of sizes `m` up to half the ensemble, this traces
how reproducible the consensus is as the ensemble grows.

## Usage

``` r
check_ensemble_size(
  ensemble,
  k,
  graph = NULL,
  sizes = NULL,
  B = 3L,
  tol = 0.01,
  large_n_threshold = 20000,
  sample_size = 5000L,
  n_runs = 16L,
  n_cores = 1L,
  seed = NULL,
  verbose = TRUE
)

# S3 method for class 'pulse_ensemble_size'
print(x, ...)
```

## Arguments

- ensemble:

  An `"pulse_ensemble"` object or an integer label matrix (units x
  partitions).

- k:

  Integer. Number of consensus regions.

- graph:

  Optional `igraph`; if given, contiguity is repaired as in
  [`compute_consensus()`](https://jonjup.github.io/pulseR/reference/compute_consensus.md)
  (consensus partition only). Boundary refinement is never applied, as
  for `STAB` in
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md),
  so `graph` needs no stored environment matrix.

- sizes:

  Integer vector of half-ensemble sizes. Default: \\M/16\\, \\M/8\\,
  \\M/4\\, \\M/2\\, keeping sizes \\\ge 10\\.

- B:

  Integer. Split-half replicates per size. Default 3.

- tol:

  Numeric. ARI gain over the last doubling below which the curve counts
  as flat. Default 0.01.

- large_n_threshold, sample_size, n_runs, n_cores:

  Passed to
  [`compute_consensus`](https://jonjup.github.io/pulseR/reference/compute_consensus.md).

- seed:

  Optional integer; the caller's RNG state is restored.

- verbose:

  Logical.

- x:

  An object of class `"pulse_ensemble_size"`.

- ...:

  Unused.

## Value

Object of class `"pulse_ensemble_size"`: `replicates` (one row per size
and replicate), `summary` (per size: mean, min and max ARI, gain over
the previous size), `search_floor`, `converged`, `k`, `n_members`.

`print.pulse_ensemble_size` returns `x` invisibly.

## Details

Read the curve, not one number. `N_tree` is large enough when the mean
split-half ARI stops rising: `converged = TRUE` when the gain over the
last doubling is below `tol`. The full ensemble is at least as
reproducible as either half, so a flat curve at `M / 2` is a
conservative pass for `M`.

A plateau below 1 is not an ensemble-size problem. `search_floor` is the
ARI between two consensus runs on the same columns with different random
restarts. If split-half ARI is close to it, more trees will not help;
the remainder is salso search noise (raise `n_runs`) or real ambiguity
between near-equal partitions.

Run it for the `final_regions` you intend to report; convergence at one
k does not imply it at another.

Cost: `2 x B x length(sizes) + 2` consensus runs. With the defaults and
`M = 500`, 26 runs.
