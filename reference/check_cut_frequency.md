# Check how often edges are cut against their environmental distance

For every graph edge, the share of ensemble partitions in which its two
endpoints fall in different regions (the cut frequency), set against the
environmental distance across the edge. If the ensemble follows the
environment, cut frequency rises with distance.

## Usage

``` r
check_cut_frequency(
  ensemble,
  graph,
  distance = NULL,
  reference = NULL,
  n_bins = 20L
)

# S3 method for class 'pulse_cut_frequency'
print(x, ...)

# S3 method for class 'pulse_cut_frequency'
plot(x, x_scale = c("percentile", "distance"), n_points = 3000L, ...)
```

## Arguments

- ensemble:

  An `"pulse_ensemble"` object or an integer label matrix (units x
  partitions), rows in vertex order of `graph`.

- graph:

  The `igraph` the ensemble was built on.

- distance:

  Numeric, one value per edge of `graph`. Default
  `igraph::E(graph)$weight`. Edges with `NA` are left out: set bridge
  edges to `NA` to keep their penalty off the axis.

- reference:

  Optional second ensemble on the same graph (see Details).

- n_bins:

  Integer. Number of equal-count distance bins. Default 20.

- x:

  An object of class `"pulse_cut_frequency"`.

- ...:

  Unused.

- x_scale:

  `"percentile"` (default, rank of distance, robust to skew) or
  `"distance"` (raw values, bin medians).

- n_points:

  Integer. Edges drawn as background points. Default 3000.

## Value

Object of class `"pulse_cut_frequency"` with `edges` (one row per edge:
`distance`, `percentile`, `cut_freq`, `ref_freq`), `bins` (per bin:
`percentile`, `distance`, `mean`, `q90`, `ref_mean`), `summary` (`rho`,
`lift`, `mean`, `never_cut`, and the same for the reference) and `M`.
Plot it with [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

`print.pulse_cut_frequency` returns `x` invisibly.

`plot.pulse_cut_frequency` returns `x` invisibly.

## Details

Edges are grouped into `n_bins` equal-count bins of distance. Per bin
the plot shows the mean cut frequency and its 90th percentile (cut
frequencies are skewed: most edges are never cut). The horizontal line
is the overall mean, the curve expected if cutting ignored distance.

Two things push cut frequency up with distance: the tree shape (each
tree is the MST of perturbed weights, so it avoids heavy edges) and the
cut rule (`weight_exponent`, `size_influence`). To separate them, pass a
`reference` ensemble cut uniformly from the same trees:


    ref <- compute_ensemble(trees, N_tree, graph, R,
                                        weight_exponent = 0)

The gap between the curves is what the cut rule adds. \\\gamma = 0\\
cuts uniformly at random; `size_influence` is then ignored. Compare
`lift` between the two, not `rho`: rank correlation rewards the many
single-unit cuts around environmental outliers.

`rho` is the Spearman correlation between distance and cut frequency.
`lift` is the mean cut frequency in the top distance decile divided by
that in the bottom decile.

Cost: one pass over the edges per partition; memory is two integer
vectors of edge length. Seconds on 10^4 units, minutes on 2.7 x 10^5
with 500 trees.
