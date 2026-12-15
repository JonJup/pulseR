# Attach polygon geometry to a fitted typology

The fitting functions see only a graph, so the polygons have to be
supplied before anything can be mapped. This validates row alignment
once and stores the geometry as an attribute, so every later plotting
call is a one-liner.

## Usage

``` r
attach_geometry(x, geom, simplify = NULL)
```

## Arguments

- x:

  A `"pulse_regions"` or `"pulse_local_types"` object.

- geom:

  An `sf` object with one row per unit, in graph vertex order.

- simplify:

  Numeric or `NULL`. If numeric,
  [`sf::st_simplify`](https://r-spatial.github.io/sf/reference/geos_unary.html)
  tolerance (map units) applied once and cached. Large coverages carry
  far more vertices than any figure resolves; simplifying here rather
  than at draw time is the difference between seconds and minutes per
  panel.

## Value

`x`, with geometry attached.
