# Create a Spatial Network from Polygon Geometries

Constructs an igraph network object from polygon geometries based on
spatial contiguity. Polygons that share a boundary become connected
nodes in the network. The function supports two modes: an in-memory mode
that takes a single sf object, and a chunked mode that processes
multiple polygon files sequentially to handle datasets too large to fit
in memory.

## Usage

``` r
build_network(
  polygons,
  chunked = FALSE,
  min_shared_length = 0,
  connect_islands = TRUE,
  control_paths = NULL,
  return_combined_polygons = FALSE,
  queen = FALSE,
  snap = 1e-06,
  bbox_buffer = 0.01,
  verbose = TRUE
)
```

## Arguments

- polygons:

  When `chunked = FALSE`, an sf object containing polygon geometries.
  When `chunked = TRUE`, a character vector of file paths to GeoParquet
  files containing polygon chunks. Each polygon becomes a node in the
  resulting network.

- chunked:

  Logical scalar. If `FALSE` (default) polygons are processed in memory
  as a single sf object. If `TRUE` polygons are read chunk by chunk from
  the file paths supplied in `polygons`, with cross-chunk edges detected
  via bounding-box adjacency. Use the chunked path for datasets too
  large to hold in memory at once.

- min_shared_length:

  Numeric scalar \\\ge 0\\. Minimum length of shared boundary required
  for two polygons to be considered neighbors, expressed in the
  coordinate reference system's units (meters for a projected CRS,
  degrees for a geographic CRS). The default `0` keeps every touching
  pair. Any positive value triggers a per-candidate-edge boundary-length
  computation (see *Details*), which is exact but considerably slower.

- connect_islands:

  Logical scalar. If `TRUE` (default), disconnected components in the
  network are joined by bridge edges using
  [`connect_components`](https://jonjup.github.io/pulseR/reference/connect_components.md).
  Bridges are flagged and measured; see *Bridge edges*.

- control_paths:

  Optional character vector of file paths, only used when
  `chunked = TRUE`; must be the same length as `polygons`. Each file
  should contain an identifier column (`ID` or `id`) listing the polygon
  identifiers to retain; polygons whose identifiers are not listed are
  filtered out before neighbor detection. Useful when environmental data
  are stored alongside polygons in separate files and only polygons with
  matching environmental records should enter the network.

- return_combined_polygons:

  Logical scalar. If `TRUE` and `chunked = TRUE`, the function
  additionally returns a single sf object combining all polygons
  processed across chunks (restricted to the columns common to every
  chunk). Ignored in in-memory mode. Default `FALSE`.

- queen:

  Logical scalar. Contiguity rule applied *consistently* to within-chunk
  and cross-chunk edges. `FALSE` (default) uses Rook contiguity
  (polygons must share a boundary *segment*); `TRUE` uses Queen
  contiguity (a single shared boundary *point* is sufficient). Rook is
  the default: a corner contact is weak evidence that two units are
  adjacent in any physical sense, and on a grid queen contiguity doubles
  the number of edges.

- snap:

  Numeric scalar \\\ge 0\\. Snapping tolerance passed to
  [`spdep::poly2nb()`](https://r-spatial.github.io/spdep/reference/poly2nb.html)
  to absorb minor topological inconsistencies, expressed in CRS units.
  Default `1e-6`.

- bbox_buffer:

  Numeric scalar \\\ge 0\\, only used when `chunked = TRUE`. Tolerance
  added to each side of a chunk's bounding box when deciding whether two
  chunks are close enough to share edges, expressed in CRS units. Choose
  a value at least as large as `snap`; too small a value risks missing
  genuine cross-chunk edges, too large a value merely costs extra
  (harmless) pairwise checks. Default `0.01`.

- verbose:

  Logical scalar. If `TRUE` (default) progress is reported via
  [`message()`](https://rdrr.io/r/base/message.html) (stderr,
  suppressible with
  [`suppressMessages()`](https://rdrr.io/r/base/message.html)).

## Value

A list with the following elements:

- graph:

  An igraph object representing the spatial network. Nodes correspond to
  polygons (vertex ids `1..n` in input order) and edges represent
  spatial contiguity or bridges. The graph is undirected and simplified
  (no multi-edges or self-loops). Edge attributes `bridge` and
  `bridge_dist`, and graph attributes `bridge_scale_default` and (when
  bridges were added) `bridge_dist_method` are described under *Bridge
  edges*.

- polygons:

  Returned only when `chunked = FALSE`: the cleaned sf polygon object
  actually used to build the network (after validity repair and
  empty-geometry removal).

- edge_data:

  A data frame with integer columns `from` and `to` giving connected
  polygon pairs as 1-based global indices, logical `bridge` and numeric
  `bridge_dist` (meters, `NA` for contiguity edges). Bridge rows come
  last.

- chunk_meta:

  Returned only when `chunked = TRUE`: a list with one entry per chunk
  recording file paths, node count, global index range, and bounding
  box.

- combined_polygons:

  Returned only when `chunked = TRUE` and
  `return_combined_polygons = TRUE`: a single sf object combining all
  polygons processed across chunks.

## Details

Neighbor detection within a chunk (and in memory) uses
[`spdep::poly2nb()`](https://r-spatial.github.io/spdep/reference/poly2nb.html)
with the requested `queen` rule and `snap` tolerance. Cross-chunk
neighbors use the same `poly2nb()` rule and `snap`, run on the units of
each chunk pair that lie near the other chunk, so the two phases agree.
The resulting graph is undirected, since spatial contiguity is
symmetric.

In chunked mode the function operates in three phases:

1.  **Within-chunk edges.** Each chunk is read once through a single
    loader (`.load_chunk()`) that validates geometries, optionally
    filters by `control_paths`, and removes empties. Neighbors are
    detected locally and global index offsets are tracked so node ids
    remain unique across the full network.

2.  **Cross-chunk edges.** Chunk pairs whose (buffered) bounding boxes
    overlap or touch are reloaded *through the same loader* (so the row
    order matches phase 1 exactly) and the chunk-to-chunk predicate is
    evaluated. Pairs whose bounding boxes are clearly disjoint are
    skipped, which is what makes the chunked path scalable.

3.  **Assembly.** Edges are concatenated, an igraph object is built
    directly from integer vertex ids and simplified. When
    `connect_islands = TRUE` and more than one component remains,
    [`connect_components()`](https://jonjup.github.io/pulseR/reference/connect_components.md)
    is called using polygon centroids collected across chunks.

If `min_shared_length > 0`, each candidate edge is checked by computing
the length of the shared boundary
([`sf::st_intersection()`](https://r-spatial.github.io/sf/reference/geos_binary_ops.html)
reduced to its linear parts) and dropped when below the threshold. This
is exact but scales with the number of candidate edges, so it is off by
default.

If the input polygons contain an `ID` (or `id`) column, these
identifiers are stored as the `polygon_id` vertex attribute. In chunked
mode, chunks without such a column give `NA` ids.

## Note

This function depends on a package-internal
[`connect_components()`](https://jonjup.github.io/pulseR/reference/connect_components.md)
helper (used when `connect_islands = TRUE`) which must accept either a
`polygons` or a `centroids` argument alongside the graph.

## Bridge edges

Edges added by `connect_islands = TRUE` are not contiguity. Every edge
carries `bridge` (`TRUE` for bridges) and `bridge_dist` (bridge length
in meters, `NA` otherwise). The length is measured differently in the
two modes, recorded in the graph attribute `bridge_dist_method`:

- In memory (`"boundary"`):

  shortest polygon-to-polygon distance.

- Chunked (`"centroid"`):

  centroid-to-centroid distance, because the polygons are no longer in
  memory. It is always at least the boundary distance, so the two modes
  do not give identical bridge penalties for the same data.

The graph attribute `bridge_scale_default` holds the default length
scale for the bridge penalty in
[`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md):
the median, over units with a contiguity neighbor, of the centroid
distance to the nearest such neighbor (meters).
[`compute_all_signatures`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md)
excludes bridges from Level 3 neighborhoods by default.

## Coordinate reference system

All distance-like arguments (`min_shared_length`, `snap`, `bbox_buffer`)
and centroid-based component joining are interpreted in the CRS of the
data. For a geographic (longitude/latitude) CRS these are degrees and
centroids are planar approximations; a warning is emitted. Project to a
suitable equal-area or local CRS for metric thresholds. In chunked mode
every chunk must share one CRS; a mismatch is a hard error.

## See also

[`poly2nb`](https://r-spatial.github.io/spdep/reference/poly2nb.html)
for neighbor detection,
[`make_empty_graph`](https://r.igraph.org/reference/make_empty_graph.html)
for graph construction.

## Examples

``` r
# --- In-memory mode (pulse_grid: 300 cells of 1 km, EPSG:3035) ---
network <- build_network(pulse_grid, verbose = FALSE)
network$graph
#> IGRAPH eef4ac7 U--- 300 565 -- 
#> + attr: bridge_scale_default (g/n), polygon_id (v/n), bridge (e/l),
#> | bridge_dist (e/n), eid (e/n)
#> + edges from eef4ac7:
#>  [1]  1-- 2  1--21  2-- 3  2--22  3-- 4  3--23  4-- 5  4--24  5-- 6  5--25
#> [11]  6-- 7  6--26  7-- 8  7--27  8-- 9  8--28  9--10  9--29 10--11 10--30
#> [21] 11--12 11--31 12--13 12--32 13--14 13--33 14--15 14--34 15--16 15--35
#> [31] 16--17 16--36 17--18 17--37 18--19 18--38 19--20 19--39 20--40 21--22
#> [41] 21--41 22--23 22--42 23--24 23--43 24--25 24--44 25--26 25--45 26--27
#> [51] 26--46 27--28 27--47 28--29 28--48 29--30 29--49 30--31 30--50 31--32
#> [61] 31--51 32--33 32--52 33--34 33--53 34--35 34--54 35--36 35--55 36--37
#> + ... omitted several edges
igraph::ecount(network$graph)
#> [1] 565

# Queen contiguity also links cells that only touch at a corner
queen <- build_network(pulse_grid, queen = TRUE, verbose = FALSE)
igraph::ecount(queen$graph)
#> [1] 1097

# Require at least 500 m of shared boundary (meters, because the CRS is
# projected): this drops the corner-only links. Slow on large inputs, so
# shown on a 3 x 3 corner of the grid.
xy     <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(pulse_grid)))
corner <- pulse_grid[xy[, 1] < min(xy[, 1]) + 3000 &
                     xy[, 2] < min(xy[, 2]) + 3000, ]
igraph::ecount(build_network(corner, queen = TRUE, verbose = FALSE)$graph)
#> [1] 20
igraph::ecount(build_network(corner, queen = TRUE, min_shared_length = 500,
                             verbose = FALSE)$graph)
#> [1] 12

# --- Chunked mode: polygons split across GeoParquet files ---
if (requireNamespace("sfarrow", quietly = TRUE) &&
    requireNamespace("arrow", quietly = TRUE)) {
  dir <- file.path(tempdir(), "pulse_chunks")
  dir.create(dir, showWarnings = FALSE)
  x     <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(pulse_grid)))[, 1]
  west  <- x < stats::median(x)
  files <- file.path(dir, c("west.parquet", "east.parquet"))
  sfarrow::st_write_parquet(pulse_grid[west, ], files[1])
  sfarrow::st_write_parquet(pulse_grid[!west, ], files[2])

  chunked <- build_network(files, chunked = TRUE,
                           return_combined_polygons = TRUE, verbose = FALSE)
  igraph::ecount(chunked$graph)   # edges across the two files are found too

  # Keep only polygons listed in a control file (here: drop every 10th ID)
  keep_file <- file.path(dir, "keep.parquet")
  arrow::write_parquet(data.frame(ID = pulse_grid$ID[pulse_grid$ID %% 10 != 0]),
                       keep_file)
  filtered <- build_network(files, chunked = TRUE,
                            control_paths = rep(keep_file, 2), verbose = FALSE)
  igraph::vcount(filtered$graph)

  unlink(dir, recursive = TRUE)
}
#> Warning: This is an initial implementation of Parquet/Feather file support and
#> geo metadata. This is tracking version 0.1.0 of the metadata
#> (https://github.com/geopandas/geo-arrow-spec). This metadata
#> specification may change and does not yet make stability promises.  We
#> do not yet recommend using this in a production setting unless you are
#> able to rewrite your Parquet/Feather files.
#> Warning: This is an initial implementation of Parquet/Feather file support and
#> geo metadata. This is tracking version 0.1.0 of the metadata
#> (https://github.com/geopandas/geo-arrow-spec). This metadata
#> specification may change and does not yet make stability promises.  We
#> do not yet recommend using this in a production setting unless you are
#> able to rewrite your Parquet/Feather files.
```
