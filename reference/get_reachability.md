# k-order reachability matrix

k-order reachability matrix

## Usage

``` r
get_reachability(graph, k_order)
```

## Arguments

- graph:

  An `igraph` object.

- k_order:

  Integer \\\ge 1\\, neighborhood order.

## Value

Sparse binary symmetric `CsparseMatrix`: the non-zero pattern of \\(A +
I)^k\\.

## Details

The pattern of \\(A + I)^k\\ marks every unit within \\k\\ graph steps,
the focal unit included. Graph steps rather than a distance buffer keep
neighborhoods on the same adjacency that defines regions, so a
neighborhood never jumps across a gap that the network does not bridge.
