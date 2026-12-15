# Plot fitted mosaic types

Plot fitted mosaic types

## Usage

``` r
plot_mosaic_types(
  x,
  what = c("map", "confidence", "entropy", "signatures", "ordination", "validity",
    "saturation", "sizes"),
  signatures = NULL,
  geom = NULL,
  palette = NULL,
  class_labels = NULL,
  na_colour = "#EDEDED",
  rescale_confidence = TRUE,
  n_sample = 3000L,
  raster = "auto",
  raster_px = 2000,
  ...
)
```

## Arguments

- x:

  A `"pulse_mosaic_types"` object.

- what:

  One of:

  `"map"`

  :   Mosaic types in space, faded by confidence. Polygons with no
      signature render in `na_colour`, not as a class.

  `"confidence"`, `"entropy"`

  :   Uncertainty surfaces.

  `"signatures"`

  :   The fingerprint figure: mean class-by-class co-occurrence per
      mosaic type, lower triangle, never-occurring combinations in
      white. Needs `signatures`.

  `"ordination"`

  :   Signatures in two dimensions, colored by mosaic type. Needs
      `signatures`.

  `"validity"`

  :   Every validity index against `k`, with the selection marked.

  `"saturation"`

  :   Distribution of pairwise signature distances against the metric
      ceiling. Read this before any of the others: a spike at the
      ceiling means the partition is close to arbitrary. Needs
      `signatures`.

  `"sizes"`

  :   Effective size of each mosaic type.

- signatures:

  The signature matrix the fit was built on, row-aligned to `x$valid`.

- geom:

  An `sf` object, if not attached.

- palette:

  Mosaic colors; defaults to
  [`mosaic_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)`(x)`.

- class_labels:

  Optional shorter names for the classes appearing in the signature
  column names, for `what = "signatures"`.

- na_colour:

  Fill for polygons with no signature. Default light gray.

- rescale_confidence:

  Map the row maximum from \\\[1/k, 1\]\\ onto \\\[0, 1\]\\ before
  fading. Default `TRUE`.

- n_sample:

  Signatures sampled for `"ordination"` and `"saturation"`. Default
  3000.

- raster, raster_px:

  Rasterization control.

- ...:

  Unused.

## Value

A `ggplot` object.
