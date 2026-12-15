# Fuzzy co-occurrence signatures for every polygon

For focal \\f\\ the signature is the upper triangle of \\C^{(f)} =
P_w^\top A\_{N(f)} P_w\\, normalized to a probability distribution.
Rather than looping over focals, the identity \$\$C^{(f)} = \sum\_{e \in
N(f)} w_f(u_e)\\w_f(v_e)\\ m_e\$\$ is used, where \\m_e\\ is the
class-pair contribution of edge \\e\\. The whole matrix is then one
sparse product, which is orders of magnitude faster than the per-focal
implementation at large \\N\\.

## Usage

``` r
compute_all_signatures(
  mosaic_input,
  graph,
  k_order,
  coords = NULL,
  kernel = c("none", "gaussian", "exponential", "linear"),
  sigma = "global",
  drop_zero_cols = TRUE,
  block = 64L,
  digits = NULL,
  exclude_bridges = TRUE,
  verbose = TRUE
)

# S3 method for class 'pulse_signatures'
print(x, ...)
```

## Arguments

- mosaic_input:

  Numeric \\n \times c\\ membership matrix, rows in graph vertex order,
  or the list returned by
  [`as_mosaic_input`](https://jonjup.github.io/pulseR/reference/as_mosaic_input.md).

- graph:

  An `igraph` adjacency graph.

- k_order:

  Neighborhood order.

- coords:

  Centroid matrix; required when `kernel != "none"`.

- kernel, sigma:

  See
  [`compute_neighbourhood_weights`](https://jonjup.github.io/pulseR/reference/compute_neighbourhood_weights.md).

- drop_zero_cols:

  Drop class pairs that never occur. Default `TRUE`. Note this makes
  signature dimension depend on the data, so matrices from two different
  `k_order` are not column-aligned;
  [`check_k_order`](https://jonjup.github.io/pulseR/reference/check_k_order.md)
  handles that by clustering each `k` separately.

- block:

  Class-pair columns processed per sparse product. Lower it if memory is
  tight. Default 64.

- digits:

  Rounding, or `NULL` (default) for none. Rounding is lossy and only
  cosmetic. With many classes, most bins are small, and rounding sets
  them to zero: signatures lose their overlap, distances saturate and
  memberships turn crisp for no reason in the data.

- exclude_bridges:

  Drop edges flagged `bridge == TRUE` (set by
  [`build_network`](https://jonjup.github.io/pulseR/reference/build_network.md))
  before building neighborhoods, so neighborhoods never cross a bridge.
  Default `TRUE`. A graph without a `bridge` edge attribute is used
  unchanged.

- verbose:

  Logical.

- x:

  An object of class `"pulse_signatures"`.

- ...:

  Unused.

## Value

Numeric \\n \times \binom{c+1}{2}\\ matrix with `"a:b"` column names and
attribute `"exclude_bridges"`. Rows whose neighborhood contains no edge
are `NA`; with `exclude_bridges = TRUE` this includes units joined to
the rest only by bridges.

`print.pulse_signatures` returns `x` invisibly. It prints a summary, not
the matrix; `head(x)` or any subset returns plain values.
