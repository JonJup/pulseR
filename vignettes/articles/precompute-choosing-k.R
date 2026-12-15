#!/usr/bin/env Rscript
# =========================================================================== *
# precompute-choosing-k.R
#
# Runs the slow steps behind choosing-k.Rmd and saves compact results to
# precomputed/choosing-k.rds.
#
# The article prints the code between the "## ---- label ----" markers
# below (knitr::read_chunk), so the code shown is the code that ran. Edit
# those sections here, never in the Rmd. Sections labelled "hidden-*" are
# not shown.
#
# How to run:
#   1. Open the pulseR project, so the working directory is the package root.
#      Results go to precomputed/ there, which is where the article looks.
#   2. Set `mode` just below, then source this file (Ctrl + Shift + S in
#      RStudio).
#
# Start with mode = "quick" (small settings) to check that everything runs
# and to see how long each step takes. Then set mode = "full".
# "quick" writes precomputed/choosing-k-quick.rds, so it never overwrites a
# full run.
# =========================================================================== *

mode <- "quick"   # "quick" or "full"
stopifnot(mode %in% c("quick", "full"))

library(pulseR)
dir.create("precomputed", showWarnings = FALSE)

.t_start <- Sys.time()
.last    <- .t_start
.laps    <- new.env()
lap <- function(name) {
  now <- Sys.time()
  assign(name, as.numeric(difftime(now, .last, units = "secs")), envir = .laps)
  .last <<- now
  message(sprintf("[%s] %-18s done (%.1f min since start)", format(now, "%H:%M:%S"),
                  name, as.numeric(difftime(now, .t_start, units = "mins"))))
}

## ---- settings ----
cfg <- list(
  n_trees     = 200,       # trees sampled once and reused by every function
  N_tree      = 100,       # ensemble size used for all fits
  k_true      = 4,         # planted regions in the shapes landscape
  k_check     = 6,         # largest k we expect to report (ensemble-size check)
  k_range     = 2:10,      # candidate numbers of regions (tuning, null)
  k_suggest   = 1:10,      # candidate range for suggest_regions(); 1 = no regions
  stability_B = 10,        # split-half repeats behind STAB
  B           = 19,        # null replicates; smallest p-value is 1 / (B + 1)
  seed        = 1
)

## ---- hidden-quick ----
if (mode == "quick") {
  cfg <- utils::modifyList(cfg, list(B = 9, stability_B = 3))
}
message(sprintf("Mode: %s | pulseR %s", mode,
                as.character(utils::packageVersion("pulseR"))))

## ---- shapes ----
# A 30 x 30 grid of 1 km cells with four planted regions: a disc, a square,
# a triangle and the background around them. Each region shifts the mean of
# one of three predictors by `contrast` noise SDs; the background has none.
make_shapes <- function(nx = 30, ny = 30, contrast = 3, seed = 1) {
  set.seed(seed)
  bb    <- sf::st_bbox(c(xmin = 0, ymin = 0, xmax = nx * 1000, ymax = ny * 1000),
                       crs = sf::st_crs(3035))
  cells <- sf::st_make_grid(sf::st_as_sfc(bb), n = c(nx, ny))
  xy    <- sf::st_coordinates(sf::st_centroid(cells)) / 1000     # km
  x <- xy[, 1]; y <- xy[, 2]
  region <- rep(1L, nrow(xy))                                     # 1 = background
  region[(x - 8)^2 + (y - 21)^2 <= 5.5^2]           <- 2L        # disc
  region[x >= 17 & x <= 27 & y >= 17 & y <= 27]     <- 3L        # square
  region[x + y <= 14]                                <- 4L        # triangle
  means <- rbind(c(0, 0, 0), c(contrast, 0, 0), c(0, contrast, 0), c(0, 0, contrast))
  X <- means[region, ] + matrix(rnorm(nrow(xy) * 3), ncol = 3)   # noise, SD 1
  colnames(X) <- paste0("v", 1:3)
  sf::st_sf(ID = seq_len(nrow(xy)), as.data.frame(X), true_region = region,
            geometry = cells)
}
shapes <- make_shapes()
table(shapes$true_region)

## ---- setup ----
net   <- build_network(shapes, verbose = FALSE)
g     <- add_edge_weight(net, variables = c("v1", "v2", "v3"), verbose = FALSE)
trees <- sample_spanning_trees(g, n = cfg$n_trees, seed = cfg$seed, verbose = FALSE)

## ---- recover ----
fit_true <- get_regions(g, final_regions = cfg$k_true, N_tree = cfg$N_tree,
                        trees = trees, seed = cfg$seed, verbose = FALSE)
recover_tab <- table(fit = fit_true$hard_labels, truth = shapes$true_region)

## ---- hidden-lap-recover ----
lap("recover")

## ---- ensemble-size ----
fit_k   <- get_regions(g, final_regions = cfg$k_check, N_tree = cfg$n_trees, trees = trees,
                       seed = cfg$seed, verbose = FALSE)
size_k4  <- check_ensemble_size(fit_k$ensemble, k = 4, graph = g,
                               seed = cfg$seed, verbose = FALSE)
size_k6  <- check_ensemble_size(fit_k$ensemble, k = 6, graph = g,
                               seed = cfg$seed, verbose = FALSE)

## ---- hidden-lap-size ----
lap("ensemble-size")

## ---- native ----
# rpp    <- c(4, 6, 9, 12, 18, 30)
# native <- check_native_regions(trees, g, regions_per_partition = rpp,
#                                N_tree = c(50, cfg$n_trees),
#                                seed = cfg$seed, verbose = FALSE)

## ---- native-diverse ----
# The same check on a more diverse ensemble: more edges swapped per tree,
# and cuts that follow the edge weights less strictly.
# trees_div  <- sample_spanning_trees(g, n = cfg$n_trees, target_edge_turnover = 0.3,
#                                     seed = cfg$seed, verbose = FALSE)
# native_div <- check_native_regions(trees_div, g, regions_per_partition = rpp,
#                                    N_tree = cfg$n_trees, weight_exponent = 1,
#                                    seed = cfg$seed, verbose = FALSE)

## ---- hidden-lap-native ----
# lap("native")

## ---- tune ----
tuned <- tune_regions(g, trees, N_tree = cfg$N_tree, final_regions = cfg$k_range,
                      stability_B = cfg$stability_B, seed = cfg$seed, verbose = FALSE)

## ---- tune-ntree ----
by_ntree <- tune_regions(g, trees, N_tree = c(25, 50, 100, 200), final_regions = 4,
                         stability_B = 19, seed = 1, verbose = FALSE)

## ---- hidden-lap-tune ----
lap("tune")

## ---- null ----
null_fit <- compute_null_baseline(g, final_regions = cfg$k_range, N_tree = cfg$N_tree,
                                  B = cfg$B, stability_B = cfg$stability_B,
                                  observed = tuned, seed = cfg$seed, verbose = FALSE)

## ---- hidden-lap-null ----
lap("null")

## ---- suggest ----
sug <- suggest_regions(g, k_range = cfg$k_suggest, N_tree = cfg$N_tree, trees = trees,
                       B = cfg$B, seed = cfg$seed, verbose = FALSE)

## ---- hidden-lap-suggest ----
lap("suggest")

## ---- hidden-save ----
pc <- list(
  meta = list(
    pulseR  = as.character(utils::packageVersion("pulseR")),
    R       = R.version.string,
    date    = format(Sys.Date()),
    mode    = mode,
    cfg     = cfg,
    minutes = vapply(as.list(.laps), function(s) s / 60, numeric(1))),
  shapes = sf::st_drop_geometry(shapes)[, c("ID", "true_region")],
  shapes_dim = c(nx = 30L, ny = 30L),
  recover = list(table = recover_tab, labels = fit_true$hard_labels),
  size = list(summary4 = size_k4$summary, 
              summary6 = size_k6$summary, 
              converged = size_k6$converged,
              search_floor4 = size_k4$search_floor, 
              search_floor6 = size_k6$search_floor, 
              k = size_k6$k,
              n_members = size_k6$n_members),
  tuned = list(tuning_log = tuned$tuning_log, best_config = tuned$best_config,
               best_score = tuned$best_score, n_tied = tuned$n_tied,
               runner_up = tuned$runner_up, tie_rule = tuned$tie_rule),
  by_ntree = by_ntree$tuning_log,
  null = null_fit,
  sug = sug
)
out_file <- if (mode == "full") "precomputed/choosing-k.rds" else "precomputed/choosing-k-quick.rds"
saveRDS(pc, out_file, compress = "xz")
message(sprintf("Saved %s (%.1f MB)", out_file, file.size(out_file) / 1e6))
