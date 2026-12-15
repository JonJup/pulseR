# Example PULSE fit on pulse_grid

A small fitted three-level typology of
[`pulse_grid`](https://jonjup.github.io/pulseR/reference/pulse_grid.md),
stored so that examples for plotting and comparison functions run in
under a second. It shows what fitted objects look like; it is not a
recommended set of settings. Fits use small ensembles and fixed seeds.

## Usage

``` r
pulse_fit
```

## Format

A named list of three fitted objects, each covering the 300 cells of
`pulse_grid` in row order:

- regions:

  A `"pulse_regions"` object from
  [`get_regions`](https://jonjup.github.io/pulseR/reference/get_regions.md):
  three regions, fitted on `temp` and `prec`.

- local:

  A `"pulse_local_types"` object from
  [`get_local_types`](https://jonjup.github.io/pulseR/reference/get_local_types.md),
  fitted on `prec` within the regions, with `keep_models = FALSE`.

- mosaic:

  A `"pulse_mosaic_types"` object from
  [`get_mosaic_types`](https://jonjup.github.io/pulseR/reference/get_mosaic_types.md).

## Source

Fitted to `pulse_grid`; see `data-raw/pulse_fit.R` for the exact calls
and settings.

## Details

Large components (spanning trees, mixture model fits) are dropped to
keep the file small, so functions that need them, such as refitting or
ensemble diagnostics, do not work on these objects. Fit `pulse_grid`
yourself for those.

## See also

[`pulse_grid`](https://jonjup.github.io/pulseR/reference/pulse_grid.md),
[`plot_certainty`](https://jonjup.github.io/pulseR/reference/plot_certainty.md),
[`plot_margin`](https://jonjup.github.io/pulseR/reference/plot_margin.md)

## Examples

``` r
str(pulse_fit, max.level = 1)
#> List of 4
#>  $ regions:List of 19
#>   ..- attr(*, "class")= chr "pulse_regions"
#>  $ local  :List of 19
#>   ..- attr(*, "class")= chr "pulse_local_types"
#>  $ mosaic :List of 15
#>   ..- attr(*, "class")= chr "pulse_mosaic_types"
#>  $ meta   :List of 16
#>   ..- attr(*, "class")= chr "pulse_meta_types"
table(pulse_fit$regions$hard_labels)
#> 
#>   1   2   3 
#>  84  63 153 
```
