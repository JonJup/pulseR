# Kernel weights on the stored neighborhood pattern

Returns a sparse matrix with the pattern of `Rk` whose entry \\(u, f)\\
is the kernel weight of neighbor \\u\\ for focal \\f\\.

## Usage

``` r
compute_neighbourhood_weights(
  Rk,
  coords,
  kernel = c("none", "gaussian", "exponential", "linear"),
  sigma = "global"
)
```

## Arguments

- Rk:

  Reachability matrix from
  [`get_reachability`](https://jonjup.github.io/pulseR/reference/get_reachability.md).

- coords:

  Numeric \\n \times 2\\ centroid matrix.

- kernel:

  `"none"`, `"gaussian"`, `"exponential"` or `"linear"`.

- sigma:

  Bandwidth. A positive number (map units; the interpretable choice),
  `"global"` for the median of all stored positive focal-neighbor
  distances, or `"adaptive"` for a per-focal median.

## Value

Sparse `CsparseMatrix`, same pattern as `Rk`.

## Details

**Prefer a fixed `sigma` in map units.** An adaptive per-focal bandwidth
makes the spatial extent of a "landscape" vary with unit density, so two
signatures can differ because units are denser in one place, not because
the configuration of types differs. That confounds the very thing the
mosaic level is supposed to measure. A fixed radius, chosen at the
spatial scale of the landscape patterns of interest, keeps the unit
comparable across the study area.
