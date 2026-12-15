# Store the environment matrix on a graph with its own edge weights

The default Level 1 settings, `cut_rule = "ssd"` and
`refine_boundary = TRUE`, cut trees and move boundary units on the
within-region sum of squares of the environment matrix stored on the
graph (graph attribute `env`).
[`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
stores this matrix. `set_env()` stores it on a graph whose edge weights
come from elsewhere, matching rows to vertices by ID.

## Usage

``` r
set_env(
  graph,
  env,
  env_id = NULL,
  variables = NULL,
  scale = FALSE,
  verbose = TRUE
)
```

## Arguments

- graph:

  An `igraph` object, one vertex per unit, usually with an edge
  attribute `weight`.

- env:

  Data frame, matrix or sf object, one row per unit. Extra rows are
  dropped when rows are matched by ID.

- env_id:

  Name of the ID column in `env`. `NULL` (default) uses a column named
  `ID` or `id` if there is one. Rows are matched to the vertex attribute
  `polygon_id` (set by
  [`build_network`](https://jonjup.github.io/pulseR/reference/build_network.md)).
  Without an ID column or without `polygon_id`, row \\i\\ is taken to be
  vertex \\i\\, with a warning.

- variables:

  Character vector of columns to use. `NULL` (default) uses every
  numeric column except the ID column and columns named `true_*`.

- scale:

  Logical. Standardize each column to mean 0 and SD 1, dropping constant
  columns. Default `FALSE`: the matrix is stored as given, so
  transformed predictors keep their fitted weighting. Set `TRUE` for raw
  predictors on different scales.

- verbose:

  Logical. Report the size of the stored matrix and how well Euclidean
  distances on it reproduce the edge weights. Default `TRUE`.

## Value

`graph` with graph attribute `env`: a numeric matrix, one row per vertex
in vertex order, with no missing values. An `env` already on `graph` is
replaced.

## Bring your own weights

[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)
and
[`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md)
take any graph with a numeric `weight` edge attribute. The edge weights
decide which spanning trees are sampled. Under the defaults, the
environment matrix decides where each tree is cut and which boundary
units move. Both defaults stop if `graph` has no environment matrix.
There are two ways forward:

- Store a matrix with `set_env()`. For weights from a generalized
  dissimilarity model (GDM), use the I-spline-transformed predictors
  with `scale = FALSE`. GDM distance is the Manhattan distance between
  transformed predictors passed through a link function, whereas the
  cuts and the refinement use squared Euclidean distance on the same
  predictors. The two orderings are close but not identical.

- Use only the edge weights: `cut_rule = "propensity"` and
  `refine_boundary = FALSE`.

The `env` argument of
[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md)
and
[`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md)
does not replace the stored matrix. It sets only the space of the
validity indices `CH_FIT` and `R2_FIT`, which default to the stored
matrix.

[`compute_null_baseline`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
randomizes the environment matrix (Moran eigenvector sign flips) and
recomputes the weights as Euclidean distances, so it needs weights that
this matrix reproduces (correlation above 0.999). With `verbose = TRUE`,
`set_env()` reports this correlation. Weights from another model, such
as GDM, usually do not pass this check.

## See also

[`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md),
[`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md).

## Examples

``` r
g   <- build_network(pulse_grid, verbose = FALSE)$graph
env <- sf::st_drop_geometry(pulse_grid)
## Edge weights from another source; here a stand-in on one variable.
ep  <- igraph::ends(g, igraph::E(g), names = FALSE)
igraph::E(g)$weight <- abs(env$temp[ep[, 1]] - env$temp[ep[, 2]])
g   <- set_env(g, env, variables = c("temp", "prec"), scale = TRUE)
#> Stored a 300 x 2 environment matrix (temp, prec).
#> Correlation between Euclidean distances on it and E(graph)$weight: 0.592. compute_null_baseline() needs > 0.999 and will stop.
dim(igraph::graph_attr(g, "env"))
#> [1] 300   2
```
