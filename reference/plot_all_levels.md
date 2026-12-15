# Every level of the typology side by side

Pass whichever levels you have; panels are laid out in order. Region and
local-type panels share one palette so the nesting is visible. Meta-type
and mosaic panels deliberately do not, because they are not nested in
the regions and a shared palette would imply they were.

## Usage

``` r
plot_all_levels(
  regions = NULL,
  local = NULL,
  meta = NULL,
  mosaic = NULL,
  geom = NULL,
  signatures = NULL,
  ...
)
```

## Arguments

- regions, local, meta, mosaic:

  Fitted objects; any may be `NULL`.

- geom:

  An `sf` object, if not attached to the objects.

- signatures:

  Signature matrix, only needed if `mosaic` is supplied and you want its
  subtitle to carry the saturation.

- ...:

  Passed to each plotting call.

## Value

A `patchwork` object if patchwork is installed, otherwise a list of
`ggplot` objects.
