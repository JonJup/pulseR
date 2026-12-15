# Membership matrix for the mosaic level

Adapts the output of any earlier level into the \\n \times c\\ class
membership matrix the signature machinery needs, and records what the
columns mean.

## Usage

``` r
as_mosaic_input(
  x,
  use = c("memberships", "cohesion", "weighted"),
  level = c("as_is", "region"),
  normalise = FALSE,
  drop_empty = TRUE
)

# S3 method for class 'pulse_mosaic_input'
print(x, ...)
```

## Arguments

- x:

  One of:

  `"pulse_meta_types"`

  :   Cross-region meta-types. The usual input once merging is in play:
      meta-types recur across regions, so neighborhoods in different
      regions can share classes.

  `"pulse_local_types"`

  :   Region-nested local types. Note that a local type determines its
      region, so signatures built on these encode region identity and
      the mosaic level will tend to recover the region map.

  `"pulse_regions"` / `"pulse_regions_tuning"`

  :   Level-1 regions.

  A numeric matrix

  :   Used as is.

- use:

  `"memberships"` (default; rows sum to one), `"cohesion"` (the fit's
  co-association cohesion, level 1 only) or `"weighted"` (the
  un-normalized \\z \cdot w\\ of a local-type fit).

- level:

  `"as_is"` (default) or `"region"`. For local types, `"region"` sums
  each region's local-type columns back into one column. That
  aggregation is exact: local-type rows sum to one within a region, so
  the column sums reproduce the region weights. Not available for
  meta-types, which have no single parent region.

- normalise:

  Logical. Rescale rows to sum to one. The signature is bilinear in
  \\P\\, so rows that do not sum to one mean a polygon contributes
  proportionally less mass to its neighbors' signatures. That is
  defensible as an uncertainty weighting, but it is a modeling choice
  rather than a neutral one, and it interacts with the distance kernel.
  Default `FALSE` (leave the matrix as it came).

- drop_empty:

  Drop classes with no mass anywhere. They contribute only zero bins and
  inflate the signature dimension. Default `TRUE`.

- ...:

  Unused (print method).

## Value

An object of class `"pulse_mosaic_input"`: a list with `P`, `labels`,
`region_of` (parent region per column, `NA` where the class has none)
and `level`.

`print.pulse_mosaic_input` returns `x` invisibly.
