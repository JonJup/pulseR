# Signature contrast against the immediate neighborhood

Mean absolute difference between each polygon's signature and the mean
of its graph neighbors'. Near-zero everywhere means the large contiguous
mosaics are a real property of the landscape; sizeable contrasts that
nevertheless cluster into big blobs mean the overlapping neighborhoods
have smoothed real structure away, and the kernel bandwidth should be
tightened or the neighborhood order reduced.

## Usage

``` r
compute_mosaic_contrast(signatures, graph)
```

## Arguments

- signatures:

  Signature matrix.

- graph:

  The adjacency graph.

## Value

Numeric vector of length \\n\\.
