# Label-invariant configuration features for every polygon

For each unit and graph lag \\d\\, measures how often units at distance
\\d\\ share a type, relative to what the window's composition alone
would give. The result does not depend on the type labels, so a patch of
type 1 and a patch of type 3 give the same value. Pass it to
[`get_mosaic_types`](https://jonjup.github.io/pulseR/reference/get_mosaic_types.md)
as `configuration` to separate zones that differ in spatial arrangement
(patchy vs mixed) as well as in composition.

## Usage

``` r
compute_configuration(
  mosaic_input,
  graph,
  k_order,
  lags = 1:3,
  k_reference = 2L * k_order,
  coords = NULL,
  kernel = c("none", "gaussian", "exponential", "linear"),
  sigma = "global",
  kappa_floor = 0.05,
  anisotropy_lags = NULL,
  smooth_k = 0L,
  exclude_bridges = TRUE,
  verbose = TRUE
)

# S3 method for class 'pulse_configuration'
print(x, ...)
```

## Arguments

- mosaic_input:

  Numeric \\n \times c\\ membership matrix, or the list returned by
  [`as_mosaic_input`](https://jonjup.github.io/pulseR/reference/as_mosaic_input.md).

- graph:

  An `igraph` adjacency graph, vertices in row order.

- k_order:

  Neighborhood order of the window the features are summed over.

- lags:

  Integer graph lags. Default `1:3`.

- k_reference:

  Order of the reference window for the expected share. Default
  `2 * k_order`. Make it wider than the largest patch. Cost grows with
  the window size (about \\2 k^2\\ units per window on a grid).

- coords, kernel, sigma:

  Neighborhood weighting, as in
  [`compute_all_signatures`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md).

- kappa_floor:

  Lower bound on the denominator \\1 - e\\. Default 0.05.

- anisotropy_lags:

  Integer lags for the anisotropy features, or `NULL` (default, none).
  Needs `coords`.

- smooth_k:

  Order of the zone-scale smoothing window. Default `0` (no smoothing).

- exclude_bridges:

  Drop edges flagged `bridge == TRUE` first. Default `TRUE`.

- verbose:

  Logical.

- x:

  An object of class `"pulse_configuration"`.

- ...:

  Unused.

## Value

Numeric matrix, one row per polygon, with columns `"kappa_lag<d>"` and,
with `anisotropy_lags`, `"aniso_lag<d>"`; class `"pulse_configuration"`,
and attributes `same_share` (observed \\q_d\\), `expected` (\\e\\),
`lags` and `k_order`. Rows whose window has no pair at some lag are
`NA`.

`print.pulse_configuration` returns `x` invisibly. It prints a summary,
not the matrix; `head(x)` or any subset returns plain values.

## Details

Memberships are first scaled to unit length, so the similarity of two
units is the cosine \\\tilde p_u \cdot \tilde p_v\\: 1 for two identical
crisp units, 0 for two different ones. Without this, diffuse memberships
would look like fine-grained mixing.

For lag \\d\\, unit \\u\\ contributes the summed similarity to all units
exactly \\d\\ steps away, and the number of such units. Both are summed
over the focal's neighborhood with the same weights as
[`compute_all_signatures`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md),
giving the observed same-type share \\q_d\\. The share expected under
random arrangement of the window's units is \\e = \lVert \bar p
\rVert^2\\, with \\\bar p\\ the weighted mean of the scaled memberships
(for crisp input, \\\sum_c p_c^2\\) over a wider reference window of
order `k_reference`. The wider window matters: deep inside a patch the
focal window holds one type, so its own composition would predict "all
pairs alike" and hide the clumping. Against the reference composition, a
patch interior scores high and a random mix scores near 0. The feature
is \$\$\kappa_d = (q_d - e) / \max(1 - e, \code{kappa\\floor}).\$\$
\\\kappa_d = 0\\: arrangement as random; \\\kappa_d \> 0\\: clumped;
\\\kappa_d \< 0\\: alternating. The floor keeps windows dominated by one
type, where arrangement is barely defined, from producing extreme
values.

**Anisotropy.** With `anisotropy_lags`, the function also measures
whether same-type pairs line up along one direction, as in stripes or
bands. For each pair \\(u, v)\\ at lag \\d\\ it takes the bearing
\\\theta\_{uv}\\ between the two centroids and the doubled-angle vector
\\(\cos 2\theta, \sin 2\theta)\\, so that \\\theta\\ and \\\theta +
\pi\\ count as the same axis. Over the window, \$\$Z_d = \sum (s\_{uv} -
q_d)\\ e^{2 i \theta\_{uv}}, \qquad a_d = \|Z_d\| / (n_d \max(1 - e,
\code{kappa\\floor})),\$\$ with \\s\_{uv}\\ the pair similarity, \\q_d\\
the window's same-type share at that lag and \\n_d\\ the number of
pairs. Subtracting \\q_d\\ removes the graph's own directional bias (on
a lattice, more pairs in some directions than others), so only
direction-dependent similarity remains. \\a_d\\ is about 0 for isotropic
patterns, whether patchy or random, and large for bands. Taking the
modulus makes it independent of the band direction (rotation-invariant),
and it stays label-invariant. Under random arrangement \\a_d\\ is small
but positive, since it is a modulus. Use lags up to about the band
width: `1:2` for bands 1–2 units wide.

**Zone-scale smoothing.** With `smooth_k > 0`, each feature is replaced
by its weighted mean over the order-`smooth_k` neighborhood (same
weights as above; `NA` values are skipped). Patch interiors and patch
edges of one zone then share one value, so a mixture component can
describe the zone instead of splitting it into "interior" and "edge"
units. The cost is blurrier zone boundaries, about `smooth_k` steps
wide. Choose `smooth_k` below half the expected zone width. The features
stay label-invariant.

Several lags describe grain: \\\kappa_d\\ stays high across lags in
coarse patches and falls quickly in fine ones.

**Scale.** Use a neighborhood (`k_order`) at least as wide as the
largest lag, and wide enough to contain a few patches. Units deep inside
a patch otherwise see only that patch.
