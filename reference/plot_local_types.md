# Plot fitted local types

Plot fitted local types

## Usage

``` r
plot_local_types(
  x,
  what = c("map", "region", "facet", "confidence", "bic", "profiles", "sizes"),
  geom = NULL,
  regions = NULL,
  palette = NULL,
  confidence = c("own", "joint"),
  which = NULL,
  env = NULL,
  raster = "auto",
  raster_px = 2000,
  ...
)
```

## Arguments

- x:

  A `"pulse_local_types"` object.

- what:

  One of:

  `"map"`

  :   All local types, shaded within region hues.

  `"region"`

  :   One region's local types, everything else greyed out (see
      `which`). The readable way to show nesting when \\\sum G_r\\ runs
      past about 30 classes.

  `"facet"`

  :   One panel per region, that region's types only.

  `"confidence"`

  :   Local-type confidence surface.

  `"bic"`

  :   Weighted BIC against G, per region: the model selection audit. A
      curve still rising at the largest candidate means `n_local_types`
      was capped too low for that region.

  `"profiles"`

  :   Membership-weighted predictor means per local type, z-scored per
      predictor. Requires `env`.

  `"sizes"`

  :   Effective size of each local type.

- geom:

  An `sf` object, if not already attached.

- regions:

  The parent `"pulse_regions"` object. Supplying it keeps the hues
  identical to the level-1 figures.

- palette:

  Local-type colors; defaults to
  [`local_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)
  built on
  [`pulse_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)`(regions)`.

- confidence:

  `"own"` (default) uses \\z\_{irg}\\, the within-region probability of
  the assigned local type, ignoring how sure Level 1 is about the
  region; `"joint"` uses \\w\_{ir} z\_{irg}\\ of the assigned local
  type: Level 1 region membership × within-region type probability. Use
  `"joint"` for any figure that stands alone.

- which:

  Integer region, for `what = "region"`.

- env:

  Predictor matrix, for `what = "profiles"`.

- raster, raster_px:

  Rasterization control.

- ...:

  Unused.

## Value

A `ggplot` object.
