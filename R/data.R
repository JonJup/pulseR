# =============================================================================*
# Package data
#
# pulse_grid: synthetic landscape with planted regions and local types.
# pulse_fit:  small fitted three-level typology of pulse_grid for examples.
# =============================================================================*


#' Synthetic three-level landscape
#'
#' A 20 x 15 grid of 1 km cells (EPSG:3035) with planted structure:
#' three regions (signal in `temp`), two local types shared across regions
#' (signal in `prec`), and region-specific local-type proportions.
#'
#' @format An `sf` data frame with 300 rows:
#' \describe{
#'   \item{ID}{Integer cell ID.}
#'   \item{temp}{Simulated temperature; carries the region signal.}
#'   \item{prec}{Simulated precipitation; carries the local-type signal.}
#'   \item{true_region, true_local}{Planted labels for checking results. Columns named \code{true_*} are never used as predictors unless named in \code{variables}.}
#' }
#' @source Simulated; see `data-raw/pulse_grid.R`.
"pulse_grid"

#' Example PULSE fit on pulse_grid
#'
#' A small fitted three-level typology of \code{\link{pulse_grid}}, stored so
#' that examples for plotting and comparison functions run in under a second.
#' It shows what fitted objects look like; it is not a recommended set of
#' settings. Fits use small ensembles and fixed seeds.
#'
#' @format A named list of three fitted objects, each covering the 300 cells
#'   of \code{pulse_grid} in row order:
#' \describe{
#'   \item{regions}{A \code{"pulse_regions"} object from
#'     \code{\link{get_regions}}: three regions, fitted on \code{temp} and
#'     \code{prec}.}
#'   \item{local}{A \code{"pulse_local_types"} object from
#'     \code{\link{get_local_types}}, fitted on \code{prec} within the regions,
#'     with \code{keep_models = FALSE}.}
#'   \item{mosaic}{A \code{"pulse_mosaic_types"} object from
#'     \code{\link{get_mosaic_types}}.}
#' }
#' @details Large components (spanning trees, mixture model fits) are dropped
#'   to keep the file small, so functions that need them, such as refitting
#'   or ensemble diagnostics, do not work on these objects. Fit
#'   \code{pulse_grid} yourself for those.
#' @source Fitted to \code{pulse_grid}; see \code{data-raw/pulse_fit.R} for
#'   the exact calls and settings.
#' @seealso \code{\link{pulse_grid}}, \code{\link{plot_certainty}},
#'   \code{\link{plot_margin}}
#' @examples
#' str(pulse_fit, max.level = 1)
#' table(pulse_fit$regions$hard_labels)
"pulse_fit"
