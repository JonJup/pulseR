# Connect disconnected components of a spatial graph

Iteratively bridges disconnected components of an igraph object by
adding an edge between the geographically nearest pair of nodes across
components. At each step the smallest remaining component is linked to
its nearest neighbor, until the graph forms a single connected
component.

## Usage

``` r
connect_components(
  g,
  polygons = NULL,
  centroids = NULL,
  method = c("rann", "nngeo", "sf"),
  verbose = TRUE
)
```

## Arguments

- g:

  An igraph object whose vertices correspond, *in order*, to the
  features in `polygons` / `centroids`. No name-based matching is
  performed; vertex `i` is feature `i`.

- polygons:

  Optional sf polygon object, one feature per vertex of `g`. Used to
  derive `centroids` when the latter is not supplied, and, whenever
  supplied, to measure bridge length as the shortest
  boundary-to-boundary distance.

- centroids:

  Optional sf point object or sf geometry column (`sfc`) giving one
  centroid per vertex of `g`. If `NULL`, centroids are computed from
  `polygons` via
  [`st_centroid`](https://r-spatial.github.io/sf/reference/geos_unary.html).
  Whatever is supplied is reduced to its geometry, so an `sf` object and
  its `sfc` are treated identically.

- method:

  Character; nearest-neighbor backend. One of:

  `"rann"`

  :   kd-tree lookup via
      [`nn2`](https://jefferislab.github.io/RANN/reference/nn2.html).
      Fastest, but operates on planar coordinates and ignores the CRS.
      If RANN is not installed, `"sf"` is used instead, with a message.

  `"nngeo"`

  :   [`st_nn`](https://michaeldorman.github.io/nngeo/reference/st_nn.html);
      slower, but CRS-aware (geodesic distances for lon/lat data).

  `"sf"`

  :   Brute-force
      [`st_distance`](https://r-spatial.github.io/sf/reference/geos_measures.html);
      no extra dependencies. Sub-samples to 500 points per side for
      large components (deterministically, evenly spaced), so the chosen
      bridge is only approximately nearest.

- verbose:

  Logical scalar; if `TRUE` (default) progress is reported via
  [`message()`](https://rdrr.io/r/base/message.html).

## Value

The input graph `g` with additional bridge edges, guaranteed to form a
single connected component. Every edge carries the logical attribute
`bridge` (`TRUE` for added edges, `FALSE` otherwise) and the numeric
attribute `bridge_dist` (bridge length in meters; `NA` on non-bridges).
The graph attribute `bridge_dist_method` records how the length was
measured and `bridge_search_method` which backend chose the pairs. If
`g` is already connected only the attributes are added.

## Details

The greedy "smallest component first" strategy is cheap (few query
points per iteration) and tends to produce a small set of bridge edges,
but is not guaranteed to yield a Euclidean minimum spanning forest of
the components.

Either `polygons` or `centroids` must be supplied; if both are given,
`centroids` is used to choose the bridged pair. The number of centroids
(and of polygons, if given) must equal the number of vertices of `g`,
otherwise bridges would be added between the wrong nodes; a mismatch is
a hard error.

## Bridge length

The bridged pair is always chosen by nearest centroid. Its recorded
length (`bridge_dist`) depends on what is supplied:

- `"boundary"`:

  `polygons` supplied (in-memory
  [`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md)):
  shortest distance between the two polygons. A topology gap or corner
  contact gets a length near 0.

- `"centroid"`:

  only `centroids` supplied (chunked
  [`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md)):
  centroid-to-centroid distance, which is always at least the boundary
  distance, so the same bridge receives a larger penalty in
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md).

Lengths are in meters for projected and geographic CRSs (great-circle
for lon/lat), and in raw coordinate units when the data have no CRS.

## Coordinate reference system

`method = "rann"` measures distance in raw coordinate space. For a
geographic (lon/lat) CRS those are degrees, so the "nearest" pair is
only approximate; use `"nngeo"` for geodesically correct distances or
project the data first.

## See also

[`components`](https://r.igraph.org/reference/components.html)

## Examples

``` r

xy <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(pulse_grid)))
keep <- xy[,1] < 8000 | xy[,2] >11000
sub <- pulse_grid[keep,]
net <- build_network(sub, connect_islands = FALSE, verbose = FALSE)

g_connected <- connect_components(
net$graph, 
centroids = xy, 
method = "rann",
verbose = FALSE)

```
