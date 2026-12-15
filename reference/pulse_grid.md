# Synthetic three-level landscape

A 20 x 15 grid of 1 km cells (EPSG:3035) with planted structure: three
regions (signal in \`temp\`), two local types shared across regions
(signal in \`prec\`), and region-specific local-type proportions.

## Usage

``` r
pulse_grid
```

## Format

An \`sf\` data frame with 300 rows:

- ID:

  Integer cell ID.

- temp:

  Simulated temperature; carries the region signal.

- prec:

  Simulated precipitation; carries the local-type signal.

- true_region, true_local:

  Planted labels for checking results. Columns named `true_*` are never
  used as predictors unless named in `variables`.

## Source

Simulated; see \`data-raw/pulse_grid.R\`.
