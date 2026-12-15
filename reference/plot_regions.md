# Plot a fitted regionalization

Plot a fitted regionalization

## Usage

``` r
plot_regions(
  x,
  what = c("map", "crisp", "confidence", "entropy", "transition", "membership",
    "coassociation", "ordination", "tuning"),
  geom = NULL,
  palette = NULL,
  confidence = c("certainty", "margin", "cohesion"),
  which = NULL,
  margin = 0.1,
  raster = "auto",
  raster_px = 2000,
  ...
)
```

## Arguments

- x:

  A `"pulse_regions"` object.

- what:

  One of:

  `"map"`

  :   Hard regions, faded by confidence. The headline figure.

  `"crisp"`

  :   Hard regions at full saturation, no fading.

  `"confidence"`

  :   The `confidence` quantity as a continuous surface.

  `"entropy"`

  :   Normalized membership entropy.

  `"transition"`

  :   Units whose best and second-best regions are within `margin`: the
      fuzzy boundaries themselves.

  `"membership"`

  :   One faceted panel per region (see `which`).

  `"coassociation"`

  :   k x k between-region co-association heatmap.

  `"ordination"`

  :   Regions in co-association space.

  `"tuning"`

  :   Score against each searched axis.

- geom:

  An `sf` object, if not already attached.

- palette:

  Region colors; defaults to
  [`pulse_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)`(x)`.

- confidence:

  Which quantity drives the fade and the confidence surface.
  `"certainty"` (default): own-region composition membership
  \\\Pi\_{i,\mathrm{hard}\_i}\\. `"margin"`: best minus second-best
  \\\Pi\\, which isolates boundaries. `"cohesion"`: own-region cohesion.
  Cohesion shrinks with region size, so large homogeneous regions look
  uncertain; use it only to compare units within one region.
  `"membership"` is accepted as an alias for `"certainty"`.

- which:

  Integer vector of regions, for `what = "membership"`.

- margin:

  Numeric, for `what = "transition"`. Default 0.1.

- raster, raster_px:

  Rasterization control, passed to the map builder.

- ...:

  Unused.

## Value

A `ggplot` object.
