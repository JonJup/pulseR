# Plot a typology crosswalk

Figures for the output of
[`crosswalk_types`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md).
Each answers one question a crosswalk is usually run for:

- `"plane"`:

  What kind of relationship is this? Each crosswalk is a point in a unit
  square. x is the share of the external typology's information that
  PULSE does not capture, \\H(E\|P)/H(E)\\; y is the share of PULSE
  information the external typology does not capture, \\H(P\|E)/H(P)\\.
  Bottom-left: same typology. Top-left: PULSE refines the external
  typology. Bottom-right: PULSE coarsens it. Top-right: unrelated. Fill
  is crisp AMI. Accepts a `pulse_crosswalk_set` or a named list of
  crosswalks (several external typologies, or one run per part of the
  study area). For `"within_region"` results the per-region values are
  drawn as small gray points.

- `"matrix"`:

  Which type goes where? Rows are PULSE types, columns external types,
  both ordered by the first correspondence analysis axis so that 1:1
  relations form a diagonal and nesting forms blocks. Fill is the
  conditional share, square area the joint mass. Type labels carry their
  relation: `=` 1:1, `<` nested, `>` contains, `~` mixed.

- `"composition"`:

  What does each type become? One 100% bar per type, split into its
  `top_n` partners and "other", labeled inside the segments. The lookup
  view for people who own a typology.

- `"map"`:

  Where do the typologies disagree, and is it at uncertain boundaries or
  in confident cores? Units are classed by agreement and PULSE
  certainty; only disagreement is colored. With patchwork installed the
  certainty panel is added on the right.

- `"certainty"`:

  Match rate by PULSE certainty, with the overall and chance match
  rates. A rising curve means disagreement concentrates where PULSE
  itself is uncertain.

## Usage

``` r
plot_crosswalk(
  x,
  what = c("matrix", "composition", "map", "certainty", "plane"),
  basis = c("crisp", "fuzzy"),
  given = c("auto", "pulse", "external"),
  side = c("external", "pulse"),
  geom = NULL,
  id = NULL,
  fill = c("class", "support"),
  certainty_cut = 0.5,
  panel = TRUE,
  dissolve = FALSE,
  max_types = 40L,
  top_n = 3L,
  palette = NULL,
  wording = c("technical", "plain"),
  label_width = 28L,
  raster = "auto",
  raster_px = 2000,
  ...
)
```

## Arguments

- x:

  A `pulse_crosswalk`. For `what = "plane"` also a `pulse_crosswalk_set`
  or a named list of either.

- what:

  Which figure; see Details.

- basis:

  `"crisp"` (default) or `"fuzzy"` overlap. Fuzzy shares are
  membership-weighted shares, not probabilities, and figures say so in
  their caption.

- given:

  For `"matrix"`: which side the fill is conditioned on. `"auto"`
  (default) conditions on the typology with more types, so nesting shows
  as one dark cell per row or column.

- side:

  For `"composition"`: whose types get a bar. Default `"external"`.

- geom:

  For `"map"`: an sf object with one row per unit and an identifier
  column. Often the same object passed as `external`.

- id:

  Identifier column in `geom`. Defaults to the `id` used in the
  crosswalk, then `"ID"` or `"id"`.

- fill:

  For `"map"`: `"class"` (default, agreement by certainty) or
  `"support"` (continuous crosswalk support).

- certainty_cut:

  Rescaled PULSE certainty above which a unit counts as confident.
  Certainty is rescaled so that 0 is maximally undecided and 1 is a
  single type, which keeps the cut comparable across numbers of types.
  Default 0.5.

- panel:

  For `"map"`: add the certainty panel (needs patchwork). Default
  `TRUE`.

- dissolve:

  For `"map"`: union polygons by class before drawing. Much faster to
  draw for large inputs, but the union itself takes time. Default
  `FALSE`.

- max_types:

  For `"matrix"` and `"composition"`: types shown per side. Larger types
  are kept; in the matrix the rest are merged into one "other" row or
  column. Default 40.

- top_n:

  For `"composition"`: partners shown per bar. Default 3.

- palette:

  For `"composition"`: colors of the partner types, named by type label
  or in type order. Pass
  [`local_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)
  or
  [`mosaic_palette`](https://jonjup.github.io/pulseR/reference/Palettes.md)
  output to match your maps. Default: hues following the correspondence
  analysis order, so similar types get similar hues.

- wording:

  `"technical"` (default) or `"plain"` axis and legend text, for
  audiences without an information theory background.

- label_width:

  Longest type label before truncation. Default 28.

- raster, raster_px:

  Rasterization control for `"map"`, passed to the package map builder.

- ...:

  Unused.

## Value

A `ggplot` object; for `what = "map"` with `panel = TRUE` and patchwork
installed, a `patchwork`.
