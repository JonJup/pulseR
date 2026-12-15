# Plot merged meta-types

Plot merged meta-types

## Usage

``` r
plot_meta_types(
  x,
  what = c("map", "composition", "overlap", "selection", "confidence", "entropy",
    "profiles", "sizes"),
  geom = NULL,
  palette = NULL,
  region_colours = NULL,
  env = NULL,
  variables = NULL,
  rescale_confidence = TRUE,
  raster = "auto",
  raster_px = 2000,
  ...
)
```

## Arguments

- x:

  A `"pulse_meta_types"` object.

- what:

  One of:

  `"map"`

  :   Meta-types in space, faded by confidence.

  `"composition"`

  :   The diagnostic figure. One bar per meta-type, segments colored by
      the parent region of each local type it absorbed. Multi-colored
      bars mean types recur across regions and the merge has decoupled
      class from location; single-colored bars mean it has not, and the
      mosaic level will keep reproducing the region map.

  `"overlap"`

  :   Local-type distance matrix ordered by the merge tree, with a
      region annotation strip.

  `"selection"`

  :   Silhouette and ARI-with-region against `n_meta_types`. Choose on
      the second: cluster tightness is not the criterion here.

  `"confidence"`, `"entropy"`

  :   Uncertainty surfaces.

  `"profiles"`

  :   Membership-weighted predictor means per meta-type. Needs `env` and
      `variables`.

  `"sizes"`

  :   Effective size of each meta-type.

- geom:

  An `sf` object, if not attached.

- palette:

  Meta-type colors; defaults to
  [`meta_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)`(x)`.

- region_colours:

  Region colors for the annotation in `"composition"` and `"overlap"`,
  normally
  [`pulse_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)
  on the level-1 fit.

- env, variables:

  Predictor matrix and column names for `what = "profiles"`.

- rescale_confidence:

  Map the row maximum from \\\[1/M, 1\]\\ onto \\\[0, 1\]\\ before
  fading. Default `TRUE`.

- raster, raster_px:

  Rasterization control.

- ...:

  Unused.

## Value

A `ggplot` object.
