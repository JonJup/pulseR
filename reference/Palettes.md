# Similarity-ordered colors for the regions of a fit

Regions are embedded in one or two dimensions from a between-region
dissimilarity and the embedding is mapped into HCL space, so
perceptually close colors mean similar regions. Compute this once and
pass it to every plotting call for the fit; the default palette in each
function is this same call, so figures agree unless you deliberately
override.

Every local type keeps its parent region's hue and varies in luminance,
so a local-type map still reads as the region map at a glance. Without
this the two levels look like unrelated results.

Ordered by average between-meta-type distance in the space the merge was
computed in, so environmentally similar meta-types get neighboring hues.
Offset in hue from the region palette by default, because a meta-type
map that resembled the region map would mean the merge had not decoupled
class from location.

Ordered by the distance between the medoid signatures, in the same
metric the fit used.

## Usage

``` r
pulse_palette(
  x,
  method = c("auto", "ramp1d", "hue2d", "qualitative"),
  dissimilarity = NULL,
  env = NULL,
  chroma = 65,
  luminance = 65,
  hue_range = c(10, 340)
)

local_palette(x, region_colours, l_range = c(80, 38))

meta_palette(x, method = "auto", chroma = 65, luminance = 65, hue_offset = 40)

mosaic_palette(
  x,
  method = "auto",
  chroma = 60,
  luminance = 60,
  hue_offset = 200
)
```

## Arguments

- x:

  A `"pulse_mosaic_types"` object.

- method:

  `"auto"` (default), `"ramp1d"`, `"hue2d"` or `"qualitative"`. `"auto"`
  uses `"qualitative"` for \\k \le 8\\ (at that size distinguishability
  beats similarity ordering) and `"hue2d"` above it.

- dissimilarity:

  Optional k x k matrix. Defaults to \\1 - \mathrm{region\\coassoc}\\
  from the fit (how often the ensemble put two regions' members
  together), falling back to Euclidean distance between environmental
  centroids if `env` is supplied, and to no ordering if neither is
  available.

- env:

  Optional predictor matrix, one row per unit, used for centroids when
  the fit carries no co-association matrix.

- chroma, luminance:

  Numeric. HCL chroma at maximum distinctness and luminance of the
  palette. Defaults 65 and 65 print and project acceptably.

- hue_range:

  Numeric length 2, degrees, for `"ramp1d"`.

- region_colours:

  Character vector of region colors, normally from `pulse_palette` on
  the parent `"pulse_regions"` object.

- l_range:

  Numeric length 2. Luminance span within a region.

- method, chroma, luminance, hue_offset:

  Passed to the palette builder.

## Value

Character vector of `k` hex colors, named by region index.

Character vector of hex colors, one per column of `x$memberships`.

Named character vector of `n_meta_types` hex colors.

Named character vector of `n_mosaic_types` hex colors.
