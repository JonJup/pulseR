# =============================================================================*
# Level 1 validity indices and Borda aggregation
#
# The indices that tune_regions(), compute_validity() and
# compute_null_baseline() share, so observed and null values are computed
# the same way. Default Borda voters: CH_FIT (fit in the space the trees were
# cut in) and STAB (reproducibility across independent trees and cuts).
# =============================================================================*


# -----------------------------------------------------------------------------*
# 1. Indices for one consensus ----
# -----------------------------------------------------------------------------*

#' Pseudo-F (Calinski-Harabasz) and R^2 of the hard partition on `env`.
#' `env` should be the same transformed predictors whose Euclidean distance is
#' the edge dissimilarity (e.g. the GDM I-spline-transformed predictor matrix),
#' so that this is a PERMANOVA-style criterion in the space the trees were cut in.
#'
#' CH_FIT is \code{NA} when it is undefined: fewer than two non-empty regions
#' (no between-region variance, 0/0 or x/0) or one unit per region (no
#' within-region degrees of freedom). R2_FIT is \code{NA} when \code{env} is
#' constant. Neither returns \code{Inf} or \code{NaN}, so a degenerate
#' partition cannot rank first in Borda. Attribute \code{k_eff} is the number
#' of non-empty regions.
#' @keywords internal
#' @noRd
.pseudo_F_env <- function(env, hard, k) {
        X <- as.matrix(env)
        stopifnot(nrow(X) == length(hard))
        ok <- stats::complete.cases(X)
        X <- X[ok, , drop = FALSE]; h <- hard[ok]
        N <- nrow(X)
        n_k <- tabulate(h, k)
        G   <- matrix(0, k, ncol(X))
        rs  <- rowsum(X, h)
        G[as.integer(rownames(rs)), ] <- rs / pmax(n_k[as.integer(rownames(rs))], 1)
        SSW <- sum((X - G[h, , drop = FALSE])^2)
        SST <- sum(scale(X, scale = FALSE)^2)
        # SSB = SST - SSW holds for a crisp partition. (It does not hold for fuzzy
        # weights, whose rows of U^m do not sum to 1; a fuzzy CH must compute B
        # directly.)
        SSB <- SST - SSW
        k_eff <- sum(n_k > 0)
        # Degrees of freedom use the non-empty regions, so a configuration that
        # leaves a region empty is not scored as if it had k regions.
        ch <- if (k_eff >= 2L && N > k_eff) (SSB / (k_eff - 1)) / (SSW / (N - k_eff)) else NA_real_
        r2 <- if (SST > 0) SSB / SST else NA_real_
        structure(c(CH_FIT = ch, R2_FIT = r2), k_eff = k_eff)
}

#' Stop a scoring run whose consensus has fewer than two regions
#'
#' A one-region consensus has no between-region variance, so CH_FIT is
#' undefined and STAB is trivially 1. Raised as a \code{pulseR_config_error},
#' so \code{tune_regions()} logs the configuration as failed (score NA, out
#' of the Borda ranking) and \code{compute_null_baseline()} counts the
#' replicate as failed.
#' @param hard Hard labels of the consensus.
#' @param k Requested number of regions.
#' @keywords internal
#' @noRd
.check_effective_regions <- function(hard, k) {
        k_eff <- length(unique(hard[!is.na(hard)]))
        if (k_eff < 2L)
                .config_error(sprintf(paste0(
                        "the consensus for final_regions = %d has %d non-empty region(s); ",
                        "CH_FIT is undefined"), k, k_eff))
        invisible(k_eff)
}

#' Proportion of ambiguous co-association (Senbabaoglu et al. 2014), estimated
#' on random unit pairs. Ensemble-level diagnostic: independent of k.
#'
#' Pairs co-assigned in 10-90\% of partitions count as ambiguous (the
#' published defaults). A sample of pairs avoids the N x N co-association
#' matrix; 20000 pairs give a standard error below 0.004.
#' @keywords internal
#' @noRd
.pac <- function(memb, n_pairs = 20000L, lower = 0.1, upper = 0.9) {
        N <- nrow(memb)
        i <- sample.int(N, n_pairs, replace = TRUE)
        m <- sample.int(N, n_pairs, replace = TRUE)
        ok <- i != m
        ca <- rowMeans(memb[i[ok], , drop = FALSE] == memb[m[ok], , drop = FALSE])
        mean(ca > lower & ca < upper)
}

#' Split-half ensemble agreement of the consensus (STAB)
#'
#' Splits the ensemble columns at random into two disjoint halves, runs the
#' same consensus procedure at \code{k} on each half (same salso
#' \code{n_runs}, same VI moves, and contiguity repair when \code{graph} is
#' given), and records the ARI
#' between the two half-ensemble partitions; repeated \code{B} times. The
#' halves share no trees and no cuts, so STAB measures whether independent
#' sets of trees and cuts give the same regions. Each half has half the
#' columns, so STAB is a conservative estimate for the full ensemble.
#' Boundary refinement is not applied to the halves: it is driven by
#' \code{env}, which both halves share and which CH_FIT already scores, so it
#' would raise STAB without the ensemble agreeing more.
#'
#' @param memb Integer label matrix, N x M.
#' @param k Target region count.
#' @param B Number of random splits. 0 returns \code{NA}.
#' @param refine_iter,n_runs As in \code{compute_consensus()}; keep them equal
#'   to the values used for the scored fit.
#' @param graph \code{NULL}, or the graph used for contiguity repair of the
#'   scored fit. \code{NULL} skips repair in the halves.
#' @return Mean ARI over splits, or \code{NA} if \code{M < 4}.
#' @keywords internal
#' @noRd
.stability_consensus <- function(memb, k, B = 10L,
                                 large_n_threshold = 20000, sample_size = 5000L,
                                 refine_iter = 10L, n_runs = 16L, n_cores = 1L,
                                 graph = NULL, seed = NULL) {
        if (B <= 0L) return(NA_real_)
        M <- ncol(memb)
        if (M < 4L || nrow(memb) < 2L * k) return(NA_real_)
        .local_seed(seed)
        half <- M %/% 2L
        fit_half <- function(cols) tryCatch({
                m   <- memb[, cols, drop = FALSE]
                fit <- .consensus_partition(m, k, large_n_threshold, sample_size,
                                            refine_iter, n_runs, n_cores,
                                            verbose = FALSE)
                if (is.null(graph)) return(fit$labels)
                st <- .ensemble_stats(m, fit$labels, k, pi = TRUE, gvi_a = fit$salso$a)
                .enforce_contiguity(graph, fit$labels, st$Pi)
        }, error = function(e) NULL)
        aris <- vapply(seq_len(B), function(b) {
                perm <- sample.int(M)
                la <- fit_half(sort(perm[seq_len(half)]))
                lb <- fit_half(sort(perm[half + seq_len(half)]))
                if (is.null(la) || is.null(lb)) return(NA_real_)
                .adjusted_rand_index(la, lb)
        }, numeric(1))
        
        # A split whose half-estimate cannot give k regions has no reproducible
        # partition for k. It counts as ARI 0. Dropping it would favor larger
        # k, because failures become more common as k grows.
        fail <- is.na(aris)
        aris[fail] <- 0
        structure(
                mean(aris), 
                fail_share = mean(fail)
        )
}

#' One row of validity columns for a fitted consensus.
#'
#' Columns and their direction:
#'   CH_FIT, R2_FIT  fit in weight space (internal)  higher better   NA if env = NULL
#'   STAB            split-half ensemble ARI         higher better
#'   SIL_CA          mean co-association silhouette  higher better   ensemble-internal
#'   CERT            mean own-region Pi membership   higher better   ensemble-internal
#'   EVI             expected VI(draw, consensus)    lower better    ensemble-internal
#'   PAC             ambiguous co-association        lower better    ensemble-level, k-free
#' @keywords internal
#' @noRd
.consensus_cvis <- function(res, memb, env = NULL,
                            stability_B = 10L, graph = NULL,
                            refine_iter = 10L, n_runs = 16L,
                            stability_seed = NULL, large_n_threshold = 20000,
                            sample_size = 5000L, n_cores = 1L, verbose = FALSE) {
        k <- res$k; hard <- res$hard_labels
        fe <- if (is.null(env)) c(CH_FIT = NA_real_, R2_FIT = NA_real_) else .pseudo_F_env(env, hard, k)
        if (verbose && stability_B > 0L) message(sprintf("    stability (B = %d) ...", stability_B))
        stab <- .stability_consensus(memb, k, B = stability_B,
                                     large_n_threshold = large_n_threshold,
                                     sample_size = sample_size,
                                     refine_iter = refine_iter, n_runs = n_runs,
                                     n_cores = n_cores, graph = graph,
                                     seed = stability_seed)
        data.frame(CH_FIT = unname(fe["CH_FIT"]),
                   R2_FIT = unname(fe["R2_FIT"]),
                   STAB   = as.numeric(stab),
                   STAB_FAIL = .first_non_null(attr(stab, "fail_share"), NA_real_),
                   SIL_CA = res$avg_sil_width,
                   CERT   = mean(res$certainty, na.rm = TRUE),
                   EVI    = res$expected_vi,
                   PAC    = .pac(memb))
}

# -----------------------------------------------------------------------------*
# 2. Exported validity scoring ----
# -----------------------------------------------------------------------------*

#' Validity indices of a fitted regionalization
#'
#' Scores a \code{"pulse_regions"} object with the same indices that
#' \code{tune_regions()} and \code{compute_null_baseline()} use, so observed
#' and null values are directly comparable. Works on untuned fits.
#'
#' @param x A \code{"pulse_regions"} object from \code{get_regions()}.
#' @param graph Optional igraph; its stored \code{env} is used when \code{env}
#'   is \code{NULL}. When given, the STAB half fits get contiguity repair on
#'   it, so pass it if and only if \code{x} was fitted with contiguity.
#' @param env Optional matrix or data frame, one row per unit.
#' @param env_id Columns of \code{env} to drop before scoring.
#' @param stability_B,seed,large_n_threshold,sample_size,n_cores As in
#'   \code{compute_null_baseline()}.
#' @return A one-row data frame: \code{final_regions}, \code{CH_FIT},
#'   \code{R2_FIT}, \code{STAB}, \code{STAB_FAIL}, \code{SIL_CA}, \code{CERT},
#'   \code{EVI}, \code{PAC}.
#' @export
compute_validity <- function(x, graph = NULL, env = NULL, env_id = NULL,
                             stability_B = 10L, seed = NULL,
                             large_n_threshold = 20000, sample_size = 5000L,
                             n_cores = 1L) {
        if (!inherits(x, "pulse_regions"))
                stop("`x` must be a \"pulse_regions\" object from get_regions().", call. = FALSE)
        if (!is.null(graph)) {
                env <- .resolve_env(env, env_id, graph, verbose = TRUE)
        } else if (!is.null(env)) {
                env <- as.data.frame(env)
                if (!is.null(env_id)) env <- env[, setdiff(names(env), env_id), drop = FALSE]
                env <- as.matrix(env[, vapply(env, is.numeric, logical(1)), drop = FALSE])
                .warn_id_like(env, "`env_id`")
        }
        .validity_row(x, env, graph = graph, stability_B = stability_B, seed = seed,
                      large_n_threshold = large_n_threshold,
                      sample_size = sample_size, n_cores = n_cores)
}

#' @keywords internal
#' @noRd
.validity_row <- function(x, env, graph = NULL, stability_B = 10L, seed = NULL,
                          large_n_threshold = 20000, sample_size = 5000L, n_cores = 1L) {
        if (is.null(x$fit))
                stop("`x` has no consensus fit (prior_strength = Inf), so validity ",
                     "indices are undefined.", call. = FALSE)
        if (!is.null(env) && nrow(env) != length(x$hard_labels))
                stop("`env` must have one row per unit of `x`.", call. = FALSE)
        if (length(unique(stats::na.omit(x$fit$hard_labels))) < 2L)
                warning("`x` has fewer than two non-empty regions; CH_FIT is NA and ",
                        "STAB is trivially 1.", call. = FALSE)
        v <- .consensus_cvis(x$fit, x$ensemble, env = env, stability_B = stability_B,
                             graph = graph, stability_seed = seed, large_n_threshold = large_n_threshold,
                             sample_size = sample_size, n_cores = n_cores)
        cbind(data.frame(final_regions = x$k), v)
}

# -----------------------------------------------------------------------------*
# 3. Borda aggregation ----
# -----------------------------------------------------------------------------*

#' Direction of each validity column (for Borda).
#' @keywords internal
#' @noRd
.CVI_DIRECTION <- c(CH_FIT = "max", R2_FIT = "max", STAB = "max",
                    SIL_CA = "max", CERT = "max", EVI = "min", PAC = "min")

#' Columns entering the Borda aggregate by default
#'
#' Only criteria that are not functions of the co-association matrix. CH_FIT
#' is computed on the data, outside the ensemble; STAB compares independent
#' halves of it. SIL_CA, CERT, EVI and PAC are functions of the ensemble
#' itself and reward degenerate ensembles (gamma -> Inf, every tree cut the
#' same way) on the ensemble-shape axes, so they are reported but do not
#' vote.
#' @keywords internal
#' @noRd
.BORDA_COLS <- c("CH_FIT", "STAB")

#' Borda rank aggregation across voter columns
#'
#' Ranks each column of \code{df} (1 = best for its direction) and returns the
#' row-wise mean rank. NAs share the average of the unused worst ranks;
#' all-NA columns are dropped. Lower is better.
#'
#' Ranks instead of raw values because the voters are on different scales
#' (CH_FIT is unbounded, STAB is an ARI); a rank lets neither dominate.
#'
#' @param df Data frame, one column per voter.
#' @param directions Character vector, \code{"min"} or \code{"max"} per column;
#'   if named, used to select and order the columns of \code{df}.
#' @return Numeric vector of length \code{nrow(df)}; all \code{NA} if no voter
#'   has data.
#' @keywords internal
#' @noRd
.borda_score <- function(df, directions) {
        stopifnot(ncol(df) == length(directions))
        if (!is.null(names(directions))) {
                stopifnot(all(names(directions) %in% names(df)))
                df <- df[, names(directions), drop = FALSE]
        }
        n <- nrow(df)
        
        ranks_list <- Map(function(values, dir) {
                if (all(is.na(values))) return(NULL)
                r <- switch(dir,
                            min = rank(values,  na.last = "keep", ties.method = "average"),
                            max = rank(-values, na.last = "keep", ties.method = "average"),
                            stop("direction must be 'min' or 'max'", call. = FALSE))
                na_mask <- is.na(r)
                if (any(na_mask)) {
                        # NAs share the average of the unused worst ranks, so every
                        # column contributes the same total regardless of coverage.
                        m <- sum(!na_mask)
                        r[na_mask] <- mean(seq.int(m + 1L, n))
                }
                r
        }, df, directions)
        
        ranks_list <- Filter(Negate(is.null), ranks_list)
        if (!length(ranks_list)) return(rep(NA_real_, n))
        rowMeans(do.call(cbind, ranks_list))
}
#' Voter columns that have data; falls back to SIL_CA + EVI with a warning.
#' @keywords internal
#' @noRd
.borda_voters <- function(df, voters = .BORDA_COLS) {
        cols <- voters[vapply(voters, function(cc) !all(is.na(df[[cc]])), logical(1))]
        if (!length(cols)) {
                warning("No external criterion available (env = NULL, stability_B = 0); ",
                        "Borda falls back to SIL_CA + EVI, which are only meaningful ",
                        "when comparing k within one ensemble.", call. = FALSE)
                cols <- c("SIL_CA", "EVI")
        }
        cols
}

#' Score column of a tuning log, higher is better
#'
#' \code{"borda"} is minus the mean Borda rank over \code{voters}, with the
#' mean z-score of the same voters (\code{.zsum_score()}) attached as
#' attribute \code{"tiebreak"}. The other metrics return their validity column
#' (minus \code{EVI}) and no tie-break.
#' @keywords internal
#' @noRd
.derive_score_column <- function(df, metric, voters = .BORDA_COLS) {
        switch(metric,
               borda = {
                       cols <- .borda_voters(df, voters)
                       dirs <- unname(.CVI_DIRECTION[cols])
                       sub  <- df[, cols, drop = FALSE]
                       structure(-.borda_score(sub, dirs),
                                 tiebreak = .zsum_score(sub, dirs))
               },
               ch_fit        = df$CH_FIT,
               r2_fit        = df$R2_FIT,
               stability     = df$STAB,
               silhouette_ca = df$SIL_CA,
               expected_vi   = -df$EVI,
               stop("Unknown metric: ", metric, call. = FALSE))
}

#' Mean z-score across voter columns (Borda tie-break)
#'
#' Each column is oriented so that higher is better, standardized to mean 0
#' and sd 1 over its finite values, and the row-wise mean is returned.
#' Columns in \code{log_cols} are log-transformed first: CH_FIT is a variance
#' ratio, right-skewed, and one large value would otherwise set the sd.
#' Used only to order configurations that tie on Borda, so it never
#' overrides a rank difference.
#'
#' NA and -Inf get the column's lowest z, +Inf its highest. A column with
#' fewer than two finite values or zero spread contributes 0. With two rows
#' that each win one voter, every column gives +-1/sqrt(2) and the rows still
#' tie; the explicit tie rule then decides.
#'
#' @param df Data frame, one column per voter.
#' @param directions \code{"min"} or \code{"max"} per column.
#' @param log_cols Column names to log-transform.
#' @return Numeric vector of length \code{nrow(df)}, higher is better; all
#'   \code{NA} if no column has data.
#' @keywords internal
#' @noRd
.zsum_score <- function(df, directions, log_cols = "CH_FIT") {
        stopifnot(ncol(df) == length(directions))
        n <- nrow(df)
        zs <- Map(function(v, dir, nm) {
                v <- as.numeric(v)
                if (all(is.na(v))) return(NULL)
                if (nm %in% log_cols) v <- suppressWarnings(log(v))  # CH_FIT >= 0; 0 -> -Inf
                if (identical(dir, "min")) v <- -v
                else if (!identical(dir, "max"))
                        stop("direction must be 'min' or 'max'", call. = FALSE)
                ok <- is.finite(v)
                s  <- if (sum(ok) >= 2L) stats::sd(v[ok]) else NA_real_
                if (!is.finite(s) || s <= 0) return(rep(0, n))
                z <- (v - mean(v[ok])) / s
                z[!ok] <- min(z[ok])
                z[!is.na(v) & v == Inf] <- max(z[ok])
                z
        }, df, directions, names(df))
        zs <- Filter(Negate(is.null), zs)
        if (!length(zs)) return(rep(NA_real_, n))
        rowMeans(do.call(cbind, zs))
}
