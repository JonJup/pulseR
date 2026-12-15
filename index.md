# pulseR

pulseR builds a three-level typology of spatial units, with uncertainty
at every level. It follows the PULSE framework (Probabilistic Unified
Landscape Stratification Engine). You supply a map of units (polygons or
grid cells) and a table of predictors. pulseR returns:

| Level | Output | Method | Function |
|----|----|----|----|
| 1 | Contiguous regions | Ensemble of spanning-tree partitions, consensus by [salso](https://CRAN.R-project.org/package=salso) | [`get_regions()`](https://jonjup.github.io/pulseR/reference/get_regions.md) |
| 2 | Local types within each region | Membership-weighted Gaussian mixtures ([mclust](https://CRAN.R-project.org/package=mclust)) | [`get_local_types()`](https://jonjup.github.io/pulseR/reference/get_local_types.md) |
| 2b | Meta-types shared across regions | Merge local types by density overlap | [`get_meta_types()`](https://jonjup.github.io/pulseR/reference/get_meta_types.md) |
| 3 | Mosaic types | Mixture model on neighbourhood co-occurrence signatures | [`get_mosaic_types()`](https://jonjup.github.io/pulseR/reference/get_mosaic_types.md) |

Every level returns hard labels **and** graded memberships, so you can
map where a typology is clear-cut and where it is ambiguous.

pulseR is not tied to a region, taxon, or ecosystem. Any set of spatial
units with numeric predictors works.

## Installation

Install the development version from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("JonJup/pulseR")
```

Requirements:

- R \>= 4.6.0.
- The `sf` and `spdep` packages. On Linux they need the GDAL, GEOS and
  PROJ system libraries. Windows and macOS binaries bring their own.
- `ggplot2` is optional and needed only for the plotting functions.

## Example

`pulse_grid` is a small example data set: 300 grid cells with three
planted regions. The code below runs the whole pipeline:

``` r

library(pulseR)

# Build the neighbour graph and weight its edges by predictor distance
net <- build_network(pulse_grid)
g   <- add_edge_weight(net, variables = c("temp", "prec"))

# Level 1: regions
reg <- get_regions(g, final_regions = 3, N_tree = 50, seed = 1)

# Level 2: local types within regions, then meta-types across regions
loc <- get_local_types(pulse_grid, regions = reg, units = g,
                       variables = c("temp", "prec"), n_local_types = 1:4)
met <- get_meta_types(loc, n_meta_types = 2:3, seed = 1)

# Level 3: mosaic types from neighbourhood signatures
sig <- compute_all_signatures(as_mosaic_input(met), g, k_order = 2)
mos <- get_mosaic_types(sig, n_mosaic_types = 2:5, seed = 1)

# Map all levels (needs ggplot2)
plot_all_levels(regions = reg, local = loc, meta = met, mosaic = mos,
                geom = net$polygons)
```

For real analyses use a few hundred trees (`N_tree = 300`).

## What to know before you start

- **Memberships are not probabilities.** They show how consistently the
  ensemble places a unit, not the chance that its label is wrong. Use
  them to rank units by ambiguity and to map transition zones.
- **You choose the number of regions.** pulseR offers tuning
  ([`tune_regions()`](https://jonjup.github.io/pulseR/reference/tune_regions.md)),
  a suggestion against a spatial null
  ([`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)),
  and a null baseline for a fitted number
  ([`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)).
- **Match units by ID, not row order.** Pass `units = g` to later steps
  so rows are matched by `ID`.
- **Use a projected CRS.** Distances, snapping and bridge lengths use
  the units of the CRS.

## Learn more

- Start with the “Getting started with pulseR” vignette:
  [`vignette("pulseR")`](https://jonjup.github.io/pulseR/articles/pulseR.md).
- Every function has a help page, for example
  [`?get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md).
- Compare a pulseR typology with an existing one (an agency
  classification, another run) using
  [`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md).

## Getting help

Report bugs and ask questions on the [issue
tracker](https://github.com/JonJup/pulseR/issues). A reproducible
example, built on `pulse_grid` if possible, makes a fix much faster.

## License

MIT. See `LICENSE.md`.
