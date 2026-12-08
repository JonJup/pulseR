# =============================================================================*
# Edge weights: environmental dissimilarity between adjacent units
#
# The weight of an edge is the dissimilarity GROVE cuts on at Level 1. The
# matrix the weights were computed from is stored on the graph, so that the
# ssd cut rule, boundary refinement and the validity indices all work in the
# same space as the weights.
# =============================================================================*


# -----------------------------------------------------------------------------*
# 1. Exported function ----
# -----------------------------------------------------------------------------*

#' Add Environmental Dissimilarity Weights to Graph Edges
#'
#' Calculates edge weights as Euclidean distances between adjacent
#' nodes. Can use scaled environmental variables, and returns a new
#' \pkg{igraph} object with weighted edges. Supports two modes: an in-memory
#' mode where environmental variables are taken directly from \code{g$polygons},
#' and a chunked mode where they are read from one or more parquet files and
#' stacked in input order.
#'
#' @param g A list containing:
#'   \describe{
#'     \item{graph}{An \code{igraph} object representing the network structure.
#'       Vertices should be named (the names are propagated to the output).}
#'     \item{polygons}{Required when \code{chunked = FALSE}. An \pkg{sf} object
#'       containing environmental variables for each node. Row order must
#'       correspond to graph vertex order (see \strong{Node ordering}).}
#'   }
#' @param chunked Logical scalar. If \code{FALSE} (default), environmental
#'   variables are taken from \code{g$polygons}. If \code{TRUE}, they are read
#'   from the parquet files supplied via \code{files} and concatenated in input
#'   order.
#' @param files Character vector of parquet file paths providing environmental
#'   variables. Required when \code{chunked = TRUE}, ignored otherwise. The
#'   concatenated row order must match the graph vertex order.
#' @param id_col Character vector of further ID column names to exclude
#'   before weighting. Only used when \code{variables} is \code{NULL}. A
#'   column named \code{ID} or \code{id} (the column \code{build_network()}
#'   stores as \code{polygon_id}) is always excluded; name it in
#'   \code{variables} to use it. Other columns that look like IDs (integer,
#'   all distinct) only trigger a warning. Default \code{NULL}.
#' @param variables Character vector of column names to use for environmental
#'   dissimilarity. If \code{NULL} (default), all non-geometry, 
#'   non-\code{id_col} columns are used, except columns whose names start with 
#'   \code{true_} (planted labels, as in \code{\link{pulse_grid}}), which are
#'   dropped with a message. If supplied, \code{id_col} is ignored. In chunked
#'   mode, supplying \code{variables} also restricts the columns read from
#'   disk, which can substantially reduce memory use on wide parquet files.
#' @param scale Logical scalar. Standardize variables (subtract mean, divide by
#'   SD) before computing distances. Default \code{TRUE}. Set to \code{FALSE}
#'   when variables are already on a comparable scale.
#' @param prior Optional vector, one prior-typology label per vertex, stored
#'   as the vertex attribute \code{prior}.
#' @param bridge_scale Length scale \eqn{\lambda} of the bridge penalty, in
#'   meters (see \emph{Bridge penalty}). \code{NULL} (default) uses the graph
#'   attribute \code{bridge_scale_default} set by
#'   \code{\link{build_network}}. \code{Inf} switches the penalty off.
#'   This is a fixed modeling choice, not a tuning parameter:
#'   \code{\link{tune_regions}} does not vary it.
#' @param verbose Logical. Report edge and vertex counts.
#'
#' @return \code{g$graph} with edge attribute \code{weight}, the Euclidean
#'   distance between neighboring nodes in (optionally scaled) environmental
#'   space. Vertices, edges and their order are those of \code{g$graph}, and
#'   every existing attribute (for example \code{polygon_id}) is kept; vertices
#'   are named \code{"1"}, \code{"2"}, ... if unnamed. \code{eid} is set to
#'   the edge position. The graph attribute
#'   \code{env} holds the numeric matrix the distances were computed from
#'   (after dropping constant columns and, if \code{scale = TRUE},
#'   standardizing), one row per vertex. \code{\link{tune_regions}} and
#'   \code{\link{compute_null_baseline}} use it as their default \code{env},
#'   so validity indices are computed in the space the weights live in. For
#'   weights from another source (for example GDM), store the transformed
#'   predictors with \code{\link{set_env}}, which matches rows by ID.
#'
#'   Edge attributes \code{bridge}, \code{bridge_dist} and \code{weight_env}
#'   (the weight before the bridge penalty) are carried through, and the graph
#'   attributes \code{bridge_scale} (the \eqn{\lambda} used, \code{Inf} if
#'   none) and \code{bridge_dist_method} are set. Graphs without a
#'   \code{bridge} edge attribute are treated as having no bridges.
#'
#' @section Bridge penalty:
#' Bridge edges (\code{E(g$graph)$bridge}, added by
#' \code{\link{connect_components}}) join units that do not share a boundary,
#' such as an island and the mainland. Their weight is
#' \deqn{w_b = w_b^{env} + s\,(1 - e^{-d_b/\lambda}),}
#' where \eqn{w^{env}} is the environmental distance, \eqn{d_b} the bridge
#' length in meters (\code{bridge_dist}), and \eqn{s} the largest non-bridge
#' weight. The penalty is additive, so a bridge between environmentally
#' identical units is still penalized. A bridge across a topology gap
#' (\eqn{d \approx 0}) gets almost no penalty; one much longer than
#' \eqn{\lambda} is as dissimilar as the most dissimilar real neighbor pair,
#' so spanning-tree cuts strongly prefer it. Note that the chunked path of
#' \code{build_network()} measures \eqn{d} between centroids, the
#' in-memory path between boundaries.
#'
#' @section Correlated predictors:
#' Euclidean distance on standardized columns weights every column equally,
#' so \eqn{p} near-duplicate predictors (for example several temperature
#' summaries) act as one predictor weighted \eqn{p} times. The edge weights,
#' the trees and \code{CH_FIT}/\code{R2_FIT} all inherit this, because they
#' use the same matrix. Rotating to principal components changes nothing,
#' since Euclidean distance is rotation-invariant, and keeping only the
#' leading components leaves the redundant axis dominant. To re-weight:
#' (a) whiten the leading component scores (shown below; truncation limits
#' noise amplification), (b) keep one variable per correlated group, or
#' (c) use GDM I-spline-transformed predictors, which weight each variable
#' by its fitted contribution to turnover.
#' \preformatted{
#' X   <- as.data.frame(g$polygons)[, vars]
#' pc  <- stats::prcomp(X, scale. = TRUE)
#' m   <- which(cumsum(pc$sdev^2) / sum(pc$sdev^2) >= 0.9)[1]
#' pcs <- paste0("PC", seq_len(m))
#' g$polygons[pcs] <- pc$x[, seq_len(m)]
#' gw  <- add_edge_weight(g, variables = pcs, scale = TRUE)  # scale = whitening
#' }
#'
#' @section Node ordering:
#' Rows are joined on the \code{ID}/\code{id} column against the
#' \code{polygon_id} vertex attribute. If either is missing, the function
#' assumes that the i-th row of the environmental data corresponds
#' to the i-th vertex of \code{g$graph}. This contract is \emph{not} verified
#' so ensure \code{g$polygons} / the stacked parquet rows are
#' built in the same order as the graph vertices.
#'
#' @details
#' Both modes acquire the environmental variables (from \code{g$polygons} or
#' by reading and stacking \code{files}), coerce them to numeric, optionally
#' standardize them, and compute the Euclidean distance for every edge of
#' \code{g$graph}, in \code{E(g$graph)} order. A graph with loops or multiple
#' edges is simplified first, with a warning.
#'
#' Euclidean distance is used because the spanning-tree cuts and the
#' \code{"ssd"} cut rule both work with sums of squares in this space: the
#' edge weight and the Ward gain of a cut then measure the same thing.
#'
#' Variable selection precedence: if \code{variables} is supplied, it takes
#' precedence and \code{id_col} is ignored; otherwise all columns except those
#' in \code{id_col}, \code{ID}/\code{id} (and common geometry-like columns
#' such as \code{Shape},
#' \code{Shape_Length}, \code{Shape_Area}, \code{geom}, \code{geometry}) are
#' used.
#'
#' Data hygiene: columns that are entirely non-numeric after coercion trigger an
#' informative error (they are almost always a mis-classified ID/label column);
#' zero-variance columns are dropped with a warning (they cannot be scaled and
#' add nothing to a Euclidean distance); remaining missing values trigger a
#' warning because they propagate to \code{NA} edge weights, which will break a
#' downstream minimum spanning tree / SKATER step.
#'
#' Isolated vertices (degree 0) are retained in the output as isolated nodes but
#' contribute no edges; a warning is emitted when any are present.
#'
#' @seealso \code{\link{build_network}}, \code{\link{sample_spanning_trees}}.
#'
#' @examples
#' # --- In-memory ---
#' g <- build_network(pulse_grid, verbose = FALSE)
#' g_weighted <- add_edge_weight(g, variables = c("temp", "prec"))
#' # --- Chunked across parquet files ---
#' if (require(arrow, quietly = TRUE)){
#'  env <- sf::st_drop_geometry(pulse_grid)
#'  files <- file.path(tempdir(), c("env1.parquet", "env2.parquet"))
#'  arrow::write_parquet(env[1:150,], files[1])
#'  arrow::write_parquet(env[151:300, ], files[2])
#' g_chunked <- add_edge_weight(
#'   g,
#'   chunked = TRUE,
#'   files   = files,
#'   variables = c("temp", "prec"),
#'   id_col  = c("ID", "country"),
#'   verbose = FALSE
#' )
#' }
#'
#' @importFrom igraph edge_attr graph_attr set_graph_attr ends vcount ecount degree vertex_attr is_directed is_simple simplify
#' @importFrom sf st_drop_geometry
#' @importFrom stats sd
#'
#' @export
add_edge_weight <- function(g,
                            chunked         = FALSE,
                            files           = NULL,
                            id_col          = NULL,
                            variables       = NULL,
                            scale           = TRUE,
                            prior           = NULL,
                            bridge_scale    = NULL,
                            verbose         = TRUE) {
        
        
        
        # --- Input validation ------------------------------------------------*
        if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
                stop("`verbose` must be a single non-NA logical value.")
        }
        # Validate logical scalars first so later branching is well defined.
        if (!is.logical(chunked) || length(chunked) != 1L || is.na(chunked)) {
                stop("`chunked` must be a single non-NA logical value.")
        }
        if (!is.logical(scale) || length(scale) != 1L || is.na(scale)) {
                stop("`scale` must be a single non-NA logical value.")
        }
        
        # `g` must be a list carrying an igraph in `$graph`; otherwise the adjacency
        # extraction below would fail with an opaque internal error.
        if (!is.list(g)) {
                stop("`g` must be a list with a `graph` element (an igraph object).")
        }
        if (!inherits(g$graph, "igraph")) {
                stop("`g$graph` must be an igraph object.")
        }
        
        # Optional selection arguments must be character vectors if supplied.
        if (!is.null(variables) && !is.character(variables)) {
                stop("`variables` must be a character vector or NULL.")
        }
        if (!is.null(id_col) && !is.character(id_col)) {
                stop("`id_col` must be a character vector or NULL.")
        }
        .assert_bridge_scale(bridge_scale)
        
        # Mode-specific requirements.
        if (chunked) {
                if (!is.character(files) || length(files) == 0L) {
                        stop("`files` must be a non-empty character vector of parquet paths ",
                             "when `chunked = TRUE`.")
                }
                missing_files <- files[!file.exists(files)]
                if (length(missing_files)) {
                        stop("Parquet file(s) not found: ",
                             paste(missing_files, collapse = ", "), ".")
                }
        } else {
                if (is.null(g$polygons)) {
                        stop("`g$polygons` must be provided when `chunked = FALSE`.")
                }
                if (!is.null(files)) {
                        warning("`files` is ignored when `chunked = FALSE`.")
                }
        }
        
        graph <- g$graph
        # Spanning trees and contiguity are defined on undirected adjacency;
        # a directed graph (e.g. flow direction) has a different meaning.
        if (igraph::is_directed(graph))
                stop("`g$graph` must be undirected.", call. = FALSE)
        if (!igraph::is_simple(graph)) {
                warning("`g$graph` has loops or multiple edges; simplifying (first ",
                        "attribute value kept).", call. = FALSE)
                graph <- igraph::simplify(graph, edge.attr.comb = "first")
        }
        n_vertices   <- igraph::vcount(graph)
        vertex_names <- igraph::vertex_attr(graph, "name")
        if (is.null(vertex_names)) vertex_names <- as.character(seq_len(n_vertices))
        
        # --- Acquire environmental variables ---------------------------------*
        # A unit identifier column (`ID` or `id`, the columns build_network() reads
        # for `polygon_id`) never enters the distance unless named in `variables`.
        id_auto <- if (chunked) c("ID", "id") else .id_col(g$polygons)
        id_drop <- unique(c(id_col, id_auto[!is.na(id_auto)]))
        if (verbose && is.null(variables) && !chunked && !is.na(id_auto) &&
            !id_auto %in% id_col)
                message(sprintf(paste0("  Excluding identifier column `%s` from the distance; ",
                                       "name it in `variables` to include it."), id_auto))
        env_data <- if (chunked) {
                .env_from_parquet(files, variables = variables, id_col = id_drop)
        } else {
                .env_from_polygons(g$polygons, variables = variables, id_col = id_drop)
        }
        # Planted labels (`true_*`, as in pulse_grid) are numeric and would
        # otherwise enter the distance under the default selection. The `ids`
        # attribute is saved and restored because `[` drops it.
        if (is.null(variables)) {
                ids      <- attr(env_data, "ids")
                env_data <- env_data[, .drop_truth_cols(names(env_data)), drop = FALSE]
                attr(env_data, "ids") <- ids
        }
        env_data <- .align_env_rows(env_data,
                                    attr(env_data, "ids"),
                                    igraph::vertex_attr(graph, "polygon_id"),
                                    n_vertices, verbose)
        
        # --- Coerce to numeric, validate, optionally scale -------------------*
        env_matrix <- .coerce_numeric_matrix(env_data)
        
        # Columns that are entirely NA after coercion were non-numeric to begin with
        # (e.g. a stray text/ID column). Report them by name rather than silently
        # producing NA distances.
        all_na_cols <- colnames(env_matrix)[colSums(!is.na(env_matrix)) == 0L]
        if (length(all_na_cols)) {
                stop("These columns are non-numeric (all-NA after coercion) and cannot be ",
                     "used as environmental variables: ",
                     paste(all_na_cols, collapse = ", "),
                     ". Exclude them via `id_col` or restrict `variables`.")
        }
        
        # Constant columns break standardization (SD = 0 -> NaN) and add nothing to a
        # Euclidean distance, so drop them with a warning.
        col_sd     <- apply(env_matrix, 2L, stats::sd, na.rm = TRUE)
        const_cols <- colnames(env_matrix)[is.na(col_sd) | col_sd == 0]
        if (length(const_cols)) {
                warning("Dropping zero-variance variable(s): ",
                        paste(const_cols, collapse = ", "), ".")
                env_matrix <- env_matrix[, !(colnames(env_matrix) %in% const_cols),
                                         drop = FALSE]
        }
        if (ncol(env_matrix) == 0L) {
                stop("No usable (numeric, non-constant) environmental variables remain.")
        }
        
        # Partial missingness propagates to NA edge weights, which stop
        # sample_spanning_trees(); warn so the user imputes or removes them first.
        if (anyNA(env_matrix)) {
                warning("Environmental data contain missing values; affected edges will ",
                        "receive NA weights. Impute or remove NAs before clustering.")
        }
        
        # Other integer, all-distinct columns only warn: an integer-valued
        # predictor (e.g. elevation in meters) can look the same.
        .warn_id_like(env_matrix, "`id_col` or `variables`")
        
        # Standardizing gives every column the same weight in the distance.
        # This is equal weighting per column, not per process: see the
        # "Correlated predictors" section of the documentation.
        if (isTRUE(scale)) env_matrix <- base::scale(env_matrix)
        
        # --- Weights on the input graph's own edges --------------------------*
        # Computed in E(graph) order, so every vertex, edge and graph attribute of
        # the input (polygon_id, bridge flags, eid) is kept.
        isolated <- igraph::degree(graph) == 0L
        if (any(isolated)) {
                warning(sum(isolated), " vertex/vertices have no neighbours; they are ",
                        "retained as isolated nodes in the output but contribute no edges.")
        }
        ep    <- igraph::ends(graph, igraph::E(graph), names = FALSE)
        w_env <- unname(sqrt(rowSums((env_matrix[ep[, 1], , drop = FALSE] -
                                      env_matrix[ep[, 2], , drop = FALSE])^2)))
        br    <- .bridge_info(graph, bridge_scale)
        w     <- .bridge_penalty(w_env, br$bridge, br$dist, br$scale)
        
        out.graph <- graph
        if (is.null(igraph::vertex_attr(out.graph, "name")))
                igraph::V(out.graph)$name <- vertex_names
        igraph::E(out.graph)$weight      <- w
        igraph::E(out.graph)$weight_env  <- w_env
        igraph::E(out.graph)$bridge      <- br$bridge
        igraph::E(out.graph)$bridge_dist <- br$dist
        # sample_spanning_trees() maps tree edges back to parent edges through
        # `eid`, so it must be the edge position after any simplification.
        igraph::E(out.graph)$eid         <- seq_len(igraph::ecount(out.graph))
        
        # The matrix behind the weights, in vertex order. Validity indices and
        # the permutation null default to it (tune_regions(),
        # compute_null_baseline()).
        rownames(env_matrix) <- vertex_names
        out.graph <- igraph::set_graph_attr(out.graph, "env", env_matrix)
        out.graph <- igraph::set_graph_attr(out.graph, "bridge_scale", br$scale)
        dm <- igraph::graph_attr(graph, "bridge_dist_method")
        
        if (verbose) {
                message(sprintf("  %d edges, %d vertices.",
                                igraph::ecount(out.graph), igraph::vcount(out.graph)))
                n_br <- sum(br$bridge)
                if (n_br > 0L) {
                        if (is.infinite(br$scale)) {
                                message(sprintf("  %d bridge edge(s), not penalised (bridge_scale = Inf).",
                                                n_br))
                        } else {
                                message(sprintf(paste0("  %d bridge edge(s) penalised by length ",
                                                       "(bridge_scale = %.4g m, %s distance)."),
                                                n_br, br$scale,
                                                if (is.null(dm)) "unknown" else dm))
                        }
                }
        }
        
        # Adding the prior typology if provided.
        if (!is.null(prior)) {
                if (length(prior) != n_vertices)
                        stop(sprintf("`prior` has length %d but the graph has %d vertices.",
                                     length(prior), n_vertices), call. = FALSE)
                igraph::V(out.graph)$prior <- prior
        }
        out.graph
}


# -----------------------------------------------------------------------------*
# 2. Internal helpers ----
# -----------------------------------------------------------------------------*

#' Bridge flag, length and scale for the edges of a graph
#'
#' @param graph The input \pkg{igraph} (\code{g$graph}).
#' @param bridge_scale User value or \code{NULL}.
#' @return List with \code{bridge} (logical), \code{dist} (numeric, NA on
#'   non-bridges), both in \code{E(graph)} order, and \code{scale}.
#' @keywords internal
#' @noRd
.bridge_info <- function(graph, bridge_scale) {
        n_e    <- igraph::ecount(graph)
        out    <- list(bridge = rep(FALSE, n_e), dist = rep(NA_real_, n_e),
                       scale  = Inf)
        flag   <- igraph::edge_attr(graph, "bridge")
        idx    <- if (is.null(flag)) integer(0) else which(flag %in% TRUE)
        
        if (!length(idx)) {
                if (is.null(flag) && !is.null(bridge_scale))
                        warning("`g$graph` has no `bridge` edge attribute, so `bridge_scale` ",
                                "is ignored. Build the graph with build_network() to flag ",
                                "bridges.", call. = FALSE)
                if (!is.null(bridge_scale)) out$scale <- bridge_scale
                return(out)
        }
        
        d    <- igraph::edge_attr(graph, "bridge_dist")
        out$bridge[idx] <- TRUE
        out$dist[idx]   <- if (is.null(d)) NA_real_ else d[idx]
        
        # The default length scale is set once by build_network() from the
        # data, so the penalty is a fixed modeling choice and not a tuning axis.
        if (is.null(bridge_scale)) {
                bridge_scale <- igraph::graph_attr(graph, "bridge_scale_default")
                if (is.null(bridge_scale) || !is.finite(bridge_scale) || bridge_scale <= 0)
                        stop("The graph has ", length(idx), " bridge edge(s) but no usable ",
                             "default `bridge_scale`. Supply `bridge_scale` in metres, or Inf ",
                             "to leave bridges unpenalised.", call. = FALSE)
        }
        out$scale <- bridge_scale
        out
}


#' Coerce a data frame of environmental variables to a numeric matrix
#'
#' Column-wise coercion that keeps its shape for single-row inputs and routes
#' factors through their labels (not their integer codes, as
#' \code{data.matrix()} would). Non-numeric columns become all-\code{NA},
#' which the caller detects and reports.
#'
#' @param df A data frame of environmental variables.
#' @return A numeric matrix with the same dimensions and column names as
#'   \code{df}.
#' @keywords internal
#' @noRd
.coerce_numeric_matrix <- function(df) {
        df <- as.data.frame(df, stringsAsFactors = FALSE)
        coerced <- lapply(df, function(col) {
                if (is.numeric(col)) return(as.double(col))
                if (is.factor(col))  col <- as.character(col)
                suppressWarnings(as.numeric(col)) # genuine non-numerics -> NA (caught later)
        })
        matrix(
                unlist(coerced, use.names = FALSE),
                nrow     = nrow(df),
                ncol     = ncol(df),
                dimnames = list(NULL, names(df))
        )
}

#' Extract environmental data frame from an sf polygon object
#'
#' @param polygons An \pkg{sf} object.
#' @param variables Character vector of variable columns to keep, or
#'   \code{NULL} to keep everything except \code{id_col} and geometry-like
#'   columns.
#' @param id_col Character vector of ID columns to drop when \code{variables}
#'   is \code{NULL}.
#' @return A data frame of environmental variables (geometry dropped).
#' @keywords internal
#' @noRd
.env_from_polygons <- function(polygons, variables, id_col) {
        # Common ArcGIS-derived geometry/measurement columns to exclude alongside
        # the active sf geometry.
        geom_like <- c("Shape", "SHAPE", "Shape_Length", "Shape_Area",
                       "geom", "geometry")
        df <- sf::st_drop_geometry(polygons)
        out <- .select_env_cols(df, variables, c(id_col, geom_like))
        idc <- .id_col(df)
        if (!is.na(idc)) attr(out, "ids") <- df[[idc]]
        out
}

#' Keep the requested columns, or drop the excluded ones
#'
#' @param df A data frame.
#' @param variables Character vector of columns to keep, or \code{NULL}.
#' @param exclude Character vector of columns to drop when \code{variables}
#'   is \code{NULL}.
#' @return \code{df} restricted to the selected columns.
#' @keywords internal
#' @noRd
.select_env_cols <- function(df, variables, exclude) {
        if (!is.null(variables)) {
                miss <- setdiff(variables, names(df))
                if (length(miss))
                        stop(sprintf("Column(s) not found: %s.",
                                     paste(miss, collapse = ", ")), call. = FALSE)
                return(df[, variables, drop = FALSE])
        }
        df[, setdiff(names(df), exclude), drop = FALSE]
}

#' Read and concatenate environmental data from parquet files
#'
#' @param files Character vector of parquet file paths.
#' @param variables Character vector of variable columns to keep, or
#'   \code{NULL} to keep everything except \code{id_col} and geometry-like
#'   columns.
#' @param id_col Character vector of ID columns to drop when \code{variables}
#'   is \code{NULL}.
#' @return A data frame of environmental variables, row-stacked across files in
#'   input order.
#' @keywords internal
#' @noRd
.env_from_parquet <- function(files, variables, id_col) {
        .need("arrow")
        geom_like <- c("Shape", "SHAPE", "Shape_Length", "Shape_Area",
                       "geom", "geometry")
        
        chunks <- vector("list", length(files))
        ids    <- vector("list", length(files))
        for (i in seq_along(files)) {
                nm  <- arrow::ParquetFileReader$create(files[[i]], nmap = FALSE)$GetSchema()$names
                idc <- .id_col(stats::setNames(nm, nm))
                if (!is.null(variables)) {
                        cols <- unique(c(variables, if (!is.na(idc)) idc))
                        d <- as.data.frame(arrow::read_parquet(files[[i]], 
                                                               col_select = cols,
                                                               nmap = FALSE)
                                           )
                        chunks[[i]] <- .select_env_cols(d, variables, NULL)
                } else {
                        d <- as.data.frame(
                                arrow::read_parquet(
                                        files[[i]],
                                        nmap = FALSE
                                        )
                                )
                        chunks[[i]] <- .select_env_cols(d, NULL, c(id_col, geom_like))
                }
                # IDs are read even when `variables` excludes them, so rows can
                # be joined to graph vertices instead of trusting file order.
                ids[[i]] <- if (!is.na(idc)) as.character(d[[idc]])
        }
        out <- do.call(rbind, chunks)
        rownames(out) <- NULL
        # IDs are used only if every file has them; otherwise fall back to count.
        if (!any(vapply(ids, is.null, logical(1))))
                attr(out, "ids") <- unlist(ids, use.names = FALSE)
        out

}
#' Order environmental rows to graph vertices by ID; count check as fallback
#'
#' Joining on IDs protects against the most common silent error: a data
#' frame sorted, filtered or joined after the network was built. Without IDs
#' on both sides only the row count can be checked.
#' @keywords internal
#' @noRd
.align_env_rows <- function(env, env_ids, v_ids, n, verbose = FALSE) {
        attr(env, "ids") <- NULL
        if (is.null(env_ids) || is.null(v_ids)) {
                if (nrow(env) != n)
                        stop(sprintf(paste0("Number of environmental rows (%d) does not match ",
                                            "the number of graph vertices (%d), and no `ID`/`id` ",
                                            "column + `polygon_id` vertex attribute is available ",
                                            "to join on."), nrow(env), n), call. = FALSE)
                return(env)
        }
        env_ids <- as.character(env_ids)
        v_ids   <- as.character(v_ids)
        dup <- unique(env_ids[duplicated(env_ids)])
        if (length(dup))
                stop(sprintf("%d duplicated ID(s) in environmental data (e.g. %s).",
                             length(dup), paste(utils::head(dup, 3), collapse = ", ")),
                     call. = FALSE)
        idx <- match(v_ids, env_ids)
        if (anyNA(idx)) {
                miss <- v_ids[is.na(idx)]
                stop(sprintf("%d graph vertex/vertices have no environmental row (e.g. %s).",
                             length(miss), paste(utils::head(miss, 3), collapse = ", ")),
                     call. = FALSE)
        }
        if (verbose && length(env_ids) > n)
                message(sprintf("  Dropped %d environmental row(s) with no matching vertex.",
                                length(env_ids) - n))
        env[idx, , drop = FALSE]
}
