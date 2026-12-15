# Fraction of signature pairs at the metric ceiling

The diagnostic for the failure mode above. Above roughly 0.3 the
distance matrix is mostly constant and any partition of it is arbitrary;
smooth the signatures, aggregate to a coarser level, or raise `k`. The
0.3 threshold is a rule of thumb from simulations, not a derived bound.

## Usage

``` r
check_signature_saturation(d, method = "js", thresh = 0.95)
```

## Arguments

- d:

  A `dist` object.

- method:

  The metric used, for the ceiling. See
  [`compute_signature_distance`](https://jonjup.github.io/pulseR/reference/compute_signature_distance.md).

- thresh:

  Fraction of the ceiling counted as saturated. Default 0.95.

## Value

Numeric scalar in \\\[0,1\]\\, or `NA` for unbounded metrics.
