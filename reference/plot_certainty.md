# Distribution of assignment certainty across typology levels

One panel per supplied level, showing how strongly units belong to the
type they were assigned. Certainty is the unit's membership in its
assigned type: own-region \\\Pi\\ for regions (which can sit below the
row maximum where contiguity repair moved a unit), and the row maximum
for local, meta- and mosaic types. No geometry is needed.

## Usage

``` r
plot_certainty(
  regions = NULL,
  local = NULL,
  meta = NULL,
  mosaic = NULL,
  rescale = FALSE,
  drop_trivial = TRUE,
  type = c("histogram", "ecdf"),
  bins = 50L
)
```

## Arguments

- regions, local, meta, mosaic:

  Fitted objects (`"pulse_regions"`, `"pulse_local_types"`,
  `"pulse_meta_types"`, `"pulse_mosaic_types"`); any may be `NULL`, at
  least one is required.

- rescale:

  Logical. Map certainty from \\\[1/k, 1\]\\ onto \\\[0, 1\]\\. Default
  `FALSE`.

- drop_trivial:

  Logical. Drop units whose type had no competitor (\\k = 1\\: a
  one-region fit, or a region with a single local type). They are
  certain by construction and pile up at 1. Default `TRUE`; the number
  dropped is reported in the caption.

- type:

  `"histogram"` (default, one panel per level) or `"ecdf"` (all levels
  on one panel).

- bins:

  Number of histogram bins on \\\[0, 1\]\\. Default 50.

## Value

A `ggplot` object. The per-unit values are in `$data`.

## Details

A row of \\k\\ memberships cannot fall below \\1/k\\, so raw certainty
is not comparable across levels or fits with different numbers of types.
The dotted line marks \\1/k\\ where \\k\\ is constant within a level;
`rescale = TRUE` maps \\\[1/k, 1\]\\ onto \\\[0, 1\]\\ unit by unit.
Local types are conditional on their region: certainty is the
within-region type probability \\z\\ of the assigned type, and \\k\\ is
the number of local types in the unit's region.

Memberships do not mean the same thing at every level (ensemble
composition at Level 1, mixture posteriors for local types and
`method = "dmm"` mosaic types, fuzzifier-dependent geometry for
`method = "pam"` mosaic types). Compare a level across fits; read
differences between levels with that in mind.

## See also

[`plot_margin`](https://jonjup.github.io/pulseR/reference/plot_margin.md)

## Examples

``` r
plot_certainty(regions = pulse_fit$regions, local = pulse_fit$local,
               mosaic = pulse_fit$mosaic)

plot_certainty(regions = pulse_fit$regions, local = pulse_fit$local,
               rescale = TRUE, type = "ecdf")
```
