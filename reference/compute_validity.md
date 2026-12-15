# Validity indices of a fitted regionalization

Scores a `"pulse_regions"` object with the same indices that
[`tune_regions()`](https://jonjup.github.io/pulseR/reference/tune_regions.md)
and
[`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
use, so observed and null values are directly comparable. Works on
untuned fits.

## Usage

``` r
compute_validity(
  x,
  graph = NULL,
  env = NULL,
  env_id = NULL,
  stability_B = 10L,
  seed = NULL,
  large_n_threshold = 20000,
  sample_size = 5000L,
  n_cores = 1L
)
```

## Arguments

- x:

  A `"pulse_regions"` object from
  [`get_regions()`](https://jonjup.github.io/pulseR/reference/get_regions.md).

- graph:

  Optional igraph; its stored `env` is used when `env` is `NULL`. When
  given, the STAB half fits get contiguity repair on it, so pass it if
  and only if `x` was fitted with contiguity.

- env:

  Optional matrix or data frame, one row per unit.

- env_id:

  Columns of `env` to drop before scoring.

- stability_B, seed, large_n_threshold, sample_size, n_cores:

  As in
  [`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md).

## Value

A one-row data frame: `final_regions`, `CH_FIT`, `R2_FIT`, `STAB`,
`STAB_FAIL`, `SIL_CA`, `CERT`, `EVI`, `PAC`.
