# Distribution of the membership margin across typology levels

The margin is a unit's highest type membership minus its second highest.
Near 0, the unit sits between two types; near 1, one type dominates.
Unlike certainty, the margin has the same floor (0) at every \\k\\, so
it is the better quantity for comparing levels or fits with different
numbers of types. Local types are compared within the unit's region. No
geometry is needed.

## Usage

``` r
plot_margin(
  regions = NULL,
  local = NULL,
  meta = NULL,
  mosaic = NULL,
  threshold = 0.1,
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

- threshold:

  Margin at or below which a unit counts as transitional. Default 0.1.
  `NULL` drops the line and the percentage.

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

The dashed line and the per-panel percentage use `threshold`, the same
quantity `plot_regions(what = "transition", margin = )` maps.

## See also

[`plot_certainty`](https://jonjup.github.io/pulseR/reference/plot_certainty.md),
[`plot_regions`](https://jonjup.github.io/pulseR/reference/plot_regions.md)

## Examples

``` r
plot_margin(regions = pulse_fit$regions, local = pulse_fit$local, meta = pulse_fit$meta, mosaic = pulse_fit$mosaic)

plot_margin(regions = pulse_fit$regions, mosaic = pulse_fit$mosaic, threshold = 0.2, type = "ecdf")
```
