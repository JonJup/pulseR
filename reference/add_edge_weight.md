# Add Environmental Dissimilarity Weights to Graph Edges

Calculates edge weights as Euclidean distances between adjacent nodes.
Can use scaled environmental variables, and returns a new igraph object
with weighted edges. Supports two modes: an in-memory mode where
environmental variables are taken directly from `g$polygons`, and a
chunked mode where they are read from one or more parquet files and
stacked in input order.

## Usage

``` r
add_edge_weight(
  g,
  chunked = FALSE,
  files = NULL,
  id_col = NULL,
  variables = NULL,
  scale = TRUE,
  prior = NULL,
  bridge_scale = NULL,
  verbose = TRUE
)
```

## Arguments

- g:

  A list containing:

  graph

  :   An `igraph` object representing the network structure. Vertices
      should be named (the names are propagated to the output).

  polygons

  :   Required when `chunked = FALSE`. An sf object containing
      environmental variables for each node. Row order must correspond
      to graph vertex order (see **Node ordering**).

- chunked:

  Logical scalar. If `FALSE` (default), environmental variables are
  taken from `g$polygons`. If `TRUE`, they are read from the parquet
  files supplied via `files` and concatenated in input order.

- files:

  Character vector of parquet file paths providing environmental
  variables. Required when `chunked = TRUE`, ignored otherwise. The
  concatenated row order must match the graph vertex order.

- id_col:

  Character vector of further ID column names to exclude before
  weighting. Only used when `variables` is `NULL`. A column named `ID`
  or `id` (the column
  [`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md)
  stores as `polygon_id`) is always excluded; name it in `variables` to
  use it. Other columns that look like IDs (integer, all distinct) only
  trigger a warning. Default `NULL`.

- variables:

  Character vector of column names to use for environmental
  dissimilarity. If `NULL` (default), all non-geometry, non-`id_col`
  columns are used, except columns whose names start with `true_`
  (planted labels, as in
  [`pulse_grid`](https://jonjup.github.io/pulseR/reference/pulse_grid.md)),
  which are dropped with a message. If supplied, `id_col` is ignored. In
  chunked mode, supplying `variables` also restricts the columns read
  from disk, which can substantially reduce memory use on wide parquet
  files.

- scale:

  Logical scalar. Standardize variables (subtract mean, divide by SD)
  before computing distances. Default `TRUE`. Set to `FALSE` when
  variables are already on a comparable scale.

- prior:

  Optional vector, one prior-typology label per vertex, stored as the
  vertex attribute `prior`.

- bridge_scale:

  Length scale \\\lambda\\ of the bridge penalty, in meters (see *Bridge
  penalty*). `NULL` (default) uses the graph attribute
  `bridge_scale_default` set by
  [`build_network`](https://jonjup.github.io/pulseR/reference/build_network.md).
  `Inf` switches the penalty off. This is a fixed modeling choice, not a
  tuning parameter:
  [`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md)
  does not vary it.

- verbose:

  Logical. Report edge and vertex counts.

## Value

`g$graph` with edge attribute `weight`, the Euclidean distance between
neighboring nodes in (optionally scaled) environmental space. Vertices,
edges and their order are those of `g$graph`, and every existing
attribute (for example `polygon_id`) is kept; vertices are named `"1"`,
`"2"`, ... if unnamed. `eid` is set to the edge position. The graph
attribute `env` holds the numeric matrix the distances were computed
from (after dropping constant columns and, if `scale = TRUE`,
standardizing), one row per vertex.
[`tune_regions`](https://jonjup.github.io/pulseR/reference/tune_regions.md)
and
[`compute_null_baseline`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
use it as their default `env`, so validity indices are computed in the
space the weights live in. For weights from another source (for example
GDM), store the transformed predictors with
[`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md), which
matches rows by ID.

Edge attributes `bridge`, `bridge_dist` and `weight_env` (the weight
before the bridge penalty) are carried through, and the graph attributes
`bridge_scale` (the \\\lambda\\ used, `Inf` if none) and
`bridge_dist_method` are set. Graphs without a `bridge` edge attribute
are treated as having no bridges.

## Details

Both modes acquire the environmental variables (from `g$polygons` or by
reading and stacking `files`), coerce them to numeric, optionally
standardize them, and compute the Euclidean distance for every edge of
`g$graph`, in `E(g$graph)` order. A graph with loops or multiple edges
is simplified first, with a warning.

Euclidean distance is used because the spanning-tree cuts and the
`"ssd"` cut rule both work with sums of squares in this space: the edge
weight and the Ward gain of a cut then measure the same thing.

Variable selection precedence: if `variables` is supplied, it takes
precedence and `id_col` is ignored; otherwise all columns except those
in `id_col`, `ID`/`id` (and common geometry-like columns such as
`Shape`, `Shape_Length`, `Shape_Area`, `geom`, `geometry`) are used.

Data hygiene: columns that are entirely non-numeric after coercion
trigger an informative error (they are almost always a mis-classified
ID/label column); zero-variance columns are dropped with a warning (they
cannot be scaled and add nothing to a Euclidean distance); remaining
missing values trigger a warning because they propagate to `NA` edge
weights, which will break a downstream minimum spanning tree / SKATER
step.

Isolated vertices (degree 0) are retained in the output as isolated
nodes but contribute no edges; a warning is emitted when any are
present.

## Bridge penalty

Bridge edges (`E(g$graph)$bridge`, added by
[`connect_components`](https://jonjup.github.io/pulseR/reference/connect_components.md))
join units that do not share a boundary, such as an island and the
mainland. Their weight is \$\$w_b = w_b^{env} + s\\(1 -
e^{-d_b/\lambda}),\$\$ where \\w^{env}\\ is the environmental distance,
\\d_b\\ the bridge length in meters (`bridge_dist`), and \\s\\ the
largest non-bridge weight. The penalty is additive, so a bridge between
environmentally identical units is still penalized. A bridge across a
topology gap (\\d \approx 0\\) gets almost no penalty; one much longer
than \\\lambda\\ is as dissimilar as the most dissimilar real neighbor
pair, so spanning-tree cuts strongly prefer it. Note that the chunked
path of
[`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md)
measures \\d\\ between centroids, the in-memory path between boundaries.

## Correlated predictors

Euclidean distance on standardized columns weights every column equally,
so \\p\\ near-duplicate predictors (for example several temperature
summaries) act as one predictor weighted \\p\\ times. The edge weights,
the trees and `CH_FIT`/`R2_FIT` all inherit this, because they use the
same matrix. Rotating to principal components changes nothing, since
Euclidean distance is rotation-invariant, and keeping only the leading
components leaves the redundant axis dominant. To re-weight: (a) whiten
the leading component scores (shown below; truncation limits noise
amplification), (b) keep one variable per correlated group, or (c) use
GDM I-spline-transformed predictors, which weight each variable by its
fitted contribution to turnover.


    X   <- as.data.frame(g$polygons)[, vars]
    pc  <- stats::prcomp(X, scale. = TRUE)
    m   <- which(cumsum(pc$sdev^2) / sum(pc$sdev^2) >= 0.9)[1]
    pcs <- paste0("PC", seq_len(m))
    g$polygons[pcs] <- pc$x[, seq_len(m)]
    gw  <- add_edge_weight(g, variables = pcs, scale = TRUE)  # scale = whitening

## Node ordering

Rows are joined on the `ID`/`id` column against the `polygon_id` vertex
attribute. If either is missing, the function assumes that the i-th row
of the environmental data corresponds to the i-th vertex of `g$graph`.
This contract is *not* verified so ensure `g$polygons` / the stacked
parquet rows are built in the same order as the graph vertices.

## See also

[`build_network`](https://jonjup.github.io/pulseR/reference/build_network.md),
[`sample_spanning_trees`](https://jonjup.github.io/pulseR/reference/sample_spanning_trees.md).

## Examples

``` r
# --- In-memory ---
g <- build_network(pulse_grid, verbose = FALSE)
g_weighted <- add_edge_weight(g, variables = c("temp", "prec"))
#>   565 edges, 300 vertices.
# --- Chunked across parquet files ---
if (require(arrow, quietly = TRUE)){
 env <- sf::st_drop_geometry(pulse_grid)
 files <- file.path(tempdir(), c("env1.parquet", "env2.parquet"))
 arrow::write_parquet(env[1:150,], files[1])
 arrow::write_parquet(env[151:300, ], files[2])
g_chunked <- add_edge_weight(
  g,
  chunked = TRUE,
  files   = files,
  variables = c("temp", "prec"),
  id_col  = c("ID", "country"),
  verbose = FALSE
)
}
#> 
#> Attaching package: ‘arrow’
#> The following object is masked from ‘package:utils’:
#> 
#>     timestamp
```
