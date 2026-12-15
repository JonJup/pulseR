# Sample spanning trees from a Spatial Graph

Draws `n` spanning trees from a weighted, connected `igraph` object; a
disconnected graph is an error. The trees, together with the parent
graph's edge weights/endpoints and any resolved prior-typology
information, are bundled into a `"pulse_trees"` object that the rest of
the pipeline consumes.

## Usage

``` r
sample_spanning_trees(
  graph,
  n,
  seed = NULL,
  verbose = TRUE,
  prior_typology = NULL,
  target_edge_turnover = 0.1,
  prior_strength = 0,
  eta = NULL
)

# S3 method for class 'pulse_trees'
print(x, ...)
```

## Arguments

- graph:

  A connected `igraph` object. Edges must carry a numeric `weight`
  attribute (dissimilarity; finite and non-negative). Any `eid` edge
  attribute is overwritten with the edge position. Vertices may
  optionally carry a prior-typology attribute (see `prior_typology`).

- n:

  Integer scalar \\\ge 1\\. Number of spanning trees to sample.

- seed:

  Integer scalar or `NULL`. If supplied, used to seed the sampler; the
  caller's RNG state is restored on exit.

- verbose:

  Logical. Emit progress/diagnostic messages? Default `TRUE`.

- prior_typology:

  Optional. Either (a) a single character giving the name of a vertex
  attribute on `graph` that holds prior region labels (character /
  factor / integer); or (b) a vector of length `vcount(graph)` of such
  labels. `NA` indicates no prior at that vertex. When supplied, edges
  connecting two vertices with the same non-NA label are flagged as
  "within-prior"; their cut propensity is lowered in the cutting step
  (see `prior_strength` in
  [`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md)
  and
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)).
  Default `NULL` (no prior). Tree shape does not depend on the prior.

- target_edge_turnover:

  Numeric in \\\[0, 1)\\. Average share of the unperturbed minimum
  spanning tree's edges replaced in each sampled tree. The noise scale
  is calibrated to reach it. 0 gives `n` copies of the minimum spanning
  tree. Default 0.1.

- prior_strength:

  Numeric. Stored in the result for
  [`compute_ensemble`](https://jonjup.github.io/pulseR/reference/compute_ensemble.md);
  not used for sampling.

- eta:

  `NULL` (default) or one non-negative number. The noise multiplier:
  noise sd = `eta` times the perturbation unit (see Details). `NULL`
  calibrates it to `target_edge_turnover`; a number skips the
  calibration and `target_edge_turnover` is not used for it.
  [`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
  uses this to calibrate once for all replicates.

- x:

  An object to print (e.g. of class `"pulse_trees"`).

- ...:

  Further arguments passed to or from other methods (unused).

## Value

An object of class `"pulse_trees"`: a list with

- `edge_ids`:

  Integer matrix (`(N - 1) x n`) of parent-edge positions; column j
  holds tree j's edges in
  [`igraph::mst()`](https://r.igraph.org/reference/mst.html) order.
  Weights: `edge_weights[edge_ids[, j]]`; endpoints:
  `edge_endpoints[edge_ids[, j], ]`.

- `n_trees`:

  Number of trees sampled.

- `n_vertices`:

  Number of vertices in the original graph.

- `edge_weights`:

  Numeric vector of all parent-graph edge weights, ordered as
  `E(graph)`.

- `edge_endpoints`:

  Integer matrix (`|E| x 2`) of edge endpoint vertex indices, ordered as
  `E(graph)`.

- `seed`:

  The seed used (or `NULL`).

- `prior_labels`:

  Resolved prior labels (character vector length N), or `NULL`.

- `within_prior_edge`:

  Logical vector length \|E\| flagging within-prior edges, or `NULL`.

- `prior_strength`:

  As supplied.

- `noise_scale`, `eta`:

  Base unit of the weight perturbation (MAD of the edge weights, see
  Details) and the calibrated multiplier; the noise standard deviation
  is their product.

`print.pulse_trees` returns `x` invisibly.

## Details

The perturbation unit is the median absolute deviation (MAD) of the edge
weights. When more than half of the weights are equal, the MAD is 0 and
would remove all perturbation; the unit then falls back to
`IQR / 1.349`, then the standard deviation, then 1 (all weights equal),
with a warning.

Trees are minimum spanning trees of randomly perturbed weights, not
uniform spanning trees.
[`igraph::sample_spanning_tree()`](https://r.igraph.org/reference/sample_spanning_tree.html)
ignores weights, so its trees would keep dissimilar edges as often as
similar ones. The perturbed MST stays close to the MST, where every edge
joins similar neighbors, and the noise level is set by the share of MST
edges it replaces, which reads the same on any data set.

## See also

[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)
for the full one-call pipeline.

## Examples

``` r
g <- build_network(pulse_grid, verbose = FALSE)
g <- add_edge_weight(g, id_col = "ID", variables = c("temp", "prec"),
                     verbose = FALSE)

trees <- sample_spanning_trees(g, n = 20, seed = 1, verbose = FALSE)
trees
#> <pulse_trees>  20 trees | 300 vertices | seed = 1
dim(trees$edge_ids)   # (vertices - 1) edges x 20 trees
#> [1] 299  20

# target_edge_turnover = 0 gives n copies of the minimum spanning tree
mst <- sample_spanning_trees(g, n = 3, target_edge_turnover = 0,
                             seed = 1, verbose = FALSE)
all(mst$edge_ids == mst$edge_ids[, 1])
#> [1] TRUE

# Sample once, reuse across fits with different numbers of regions
r3 <- get_regions(g, final_regions = 3, N_tree = 20, trees = trees,
                  verbose = FALSE)
r4 <- get_regions(g, final_regions = 4, N_tree = 20, trees = trees,
                  verbose = FALSE)
```
