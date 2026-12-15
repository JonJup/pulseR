# Sweep neighborhood order and mosaic-type count

Sweep neighborhood order and mosaic-type count

## Usage

``` r
check_k_order(
  mosaic_input,
  graph,
  coords = NULL,
  k_order = 1:5,
  n_mosaic_types = 2:10,
  kernel = "none",
  sigma = "global",
  exclude_bridges = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- mosaic_input:

  Membership matrix or
  [`as_mosaic_input`](https://jonjup.github.io/pulseR/reference/as_mosaic_input.md)
  output.

- graph:

  An `igraph` adjacency graph.

- coords:

  Centroid matrix.

- k_order:

  Neighborhood orders. Default 1:5.

- n_mosaic_types:

  Candidate mosaic-type counts. Default 2:10.

- kernel, sigma, exclude_bridges:

  Passed to
  [`compute_all_signatures`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md).
  `exclude_bridges` defaults to `TRUE`.

- verbose:

  Logical. Report progress and the per-order summary. Passed on to
  [`compute_all_signatures`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md)
  and
  [`get_mosaic_types`](https://jonjup.github.io/pulseR/reference/get_mosaic_types.md).
  Default `TRUE`.

- ...:

  Passed to
  [`get_mosaic_types`](https://jonjup.github.io/pulseR/reference/get_mosaic_types.md)
  (`distance`, `metric`, `stability_B`, `sample_size`, `seed`).

## Value

A data frame with one row per (`k_order`, `n_mosaic_types`), with
attribute `"by_order"`: one row per order at its own `n_mosaic_types`.

## Details

`k` is bounded on both sides: too small and the signatures are noisy and
saturate; too large and every neighborhood converges on the global
mixture, so the signature field goes flat and the clustering returns a
few huge blobs. The returned `SAT` and `contrast` columns diagnose the
two ends.

`score` is a Borda rank among the `n_mosaic_types` candidates of one
`k_order`, so it selects `n_mosaic_types` within an order and must not
be compared across orders. The function therefore does not pick an
order. To compare orders, use the bounded columns at a fixed type count,
e.g.
`subset(res, n_mosaic_types == 6)[, c("k_order", "R2_JS", "SAT", "contrast")]`.
`R2_JS` rises with `n_mosaic_types` and may rise with `k_order` as
signatures smooth, so read it together with `SAT` and `contrast`, not
alone.
