# ---- hg_get() for simplicial_complex and q_analysis ----
#
# simplicial() and hg_qanalysis() wrap the Nestimate estimators and return
# their objects unchanged; their tables are read here.

#' Extract tables from a simplicial complex
#'
#' @param x A `simplicial_complex` object returned by [simplicial()].
#' @param ... Unused. Unrecognized arguments raise an error of class
#'   `hypergraphs_bad_input`.
#' @param what Character string specifying the table to return:
#'   * `"simplices"` (default): individual simplices.
#'   * `"f_vector"`: face counts by dimension.
#'   * `"betti"`: Betti numbers by dimension.
#'   * `"degree"`: simplicial degrees for each node, as returned by
#'     [hg_degree()].
#'   * `"validation"`: validation tests for a window complex constructed
#'     with `validate = TRUE`.
#' @param dimension Integer or `NULL`. For `what = "simplices"`, restricts
#'   the results to simplices of the specified dimension (`0` for vertices,
#'   `1` for edges, and `2` for triangles). For `what = "validation"`,
#'   restricts the results to sets of `dimension + 1` actions. Specifying
#'   a dimension for any other table raises an error of class
#'   `hypergraphs_bad_input`.
#' @param normalized Logical. For `what = "degree"`, whether to divide
#'   each count by its maximum possible value. Defaults to `FALSE`.
#'   Setting this argument to `TRUE` for any other table raises an error
#'   of class `hypergraphs_bad_input`.
#' @return A data frame whose rows and columns depend on `what`:
#'   * `"simplices"`: one row per simplex, with columns `simplex`
#'     (simplex identifier), `dimension`, `size`, and `members`
#'     (comma-separated node names).
#'   * `"f_vector"`: one row per dimension, with columns `dimension`
#'     and `count`.
#'   * `"betti"`: one row per dimension, with columns `dimension` and
#'     `betti`. The Betti numbers count connected components, loops,
#'     voids, and their higher-dimensional counterparts.
#'   * `"degree"`: one row per node, sorted by decreasing connectivity,
#'     with columns `node`, `d0`, `d1`, and so on, and `total`.
#'   * `"validation"`: one row per tested set of actions, sorted by
#'     size, p-value, and then `z`. The columns are `members`
#'     (comma-separated action names), `size`, `count` (number of
#'     windows containing exactly these actions), `n_windows` (number
#'     of windows containing this many distinct actions), `expected`
#'     (mean count under the null model), `z` (difference between the
#'     observed and expected counts, expressed in null standard
#'     deviations), `p_value`, `p_adj` (p-value adjusted using the
#'     Benjamini-Hochberg procedure across `n_tests` possible sets),
#'     `n_tests`, and `significant`.
#' @param top Integer or `NULL`. Maximum number of rows to return, applied
#'   after filtering by `dimension`. Defaults to `NULL`, which returns
#'   all rows.
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' sc <- simplicial(adj, type = "clique")
#' hg_get(sc)
#' hg_get(sc, what = "f_vector")
#' @export
hg_get.simplicial_complex <- function(x, what = c("simplices", "f_vector",
                                                  "betti", "degree",
                                                  "validation"),
                                      ..., dimension = NULL,
                                      normalized = FALSE,
                                      top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `simplicial_complex`")
  what <- .ho_match_what(what)
  # a filter the chosen table does not read is refused, never ignored
  if (!is.null(dimension) && !what %in% c("simplices", "validation")) {
    .thg_bad_input(sprintf(
      "`dimension` filters what = \"simplices\" or \"validation\", not \"%s\"",
      what))
  }
  if (!identical(what, "degree") && !isFALSE(normalized)) {
    .thg_bad_input(sprintf(
      "`normalized` applies to what = \"degree\" only, not \"%s\"", what))
  }
  if (what == "betti") {
    betti <- as.integer(hg_betti(x))
    return(.ho_top(data.frame(dimension = seq_along(betti) - 1L,
                              betti = betti), top))
  }
  if (what == "validation") {
    if (is.null(x$validation)) {
      .thg_bad_input(paste0("this complex has no validation; build it with ",
                            "simplicial(type = \"window\", validate = TRUE)"))
    }
    out <- x$validation
    if (!is.null(dimension)) {
      dimension <- .ho_check_count(dimension, "dimension", min = 1)
      out <- out[out$size == dimension + 1L, , drop = FALSE]
      rownames(out) <- NULL
    }
    return(.ho_top(out, top))
  }
  if (what == "degree") {
    return(.ho_top(.sc_degree_table(x, normalized = normalized), top))
  }
  if (what == "f_vector") {
    fv <- x$f_vector
    return(.ho_top(data.frame(dimension = seq_along(fv) - 1L,
                              count = as.integer(fv),
                              stringsAsFactors = FALSE), top))
  }
  simplices <- x$simplices
  sizes <- vapply(simplices, length, integer(1L))
  out <- data.frame(
    simplex   = seq_along(simplices),
    dimension = sizes - 1L,
    size      = sizes,
    members = vapply(simplices,
                     function(s) paste(x$nodes[s], collapse = ", "),
                     character(1L)),
    stringsAsFactors = FALSE
  )
  if (!is.null(dimension)) {
    dimension <- .ho_check_count(dimension, "dimension", min = 0)
    out <- out[out$dimension == dimension, , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Extract tables from a q-analysis
#'
#' @param x A `q_analysis` object returned by [hg_qanalysis()].
#' @param ... Unused. Unrecognized arguments raise an error of class
#'   `hypergraphs_bad_input`.
#' @param what Character string specifying the table to return:
#'   `"q_levels"` (default) for the number of q-connected components
#'   at each q-level, or `"nodes"` for the highest q-level associated
#'   with each node.
#' @return A data frame. For `what = "q_levels"`, returns one row per
#'   q-level, with columns `q` and `components`. For `what = "nodes"`,
#'   returns one row per node, with columns `node` and `max_q`.
#' @param top Integer or `NULL`. Maximum number of rows to return.
#'   Defaults to `NULL`, which returns all rows.
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' qa <- hg_qanalysis(simplicial(adj, type = "clique"))
#' hg_get(qa)
#' hg_get(qa, what = "nodes")
#' @export
hg_get.q_analysis <- function(x, what = c("q_levels", "nodes"), ...,
                              top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `q_analysis`")
  what <- .ho_match_what(what)
  if (what == "nodes") {
    sv <- x$structure_vector
    return(.ho_top(data.frame(node = names(sv), max_q = as.integer(sv),
                              stringsAsFactors = FALSE), top))
  }
  qv <- x$q_vector
  # Levels are named "q_<k>"; unnamed or otherwise named vectors fall back
  # to the descending order hg_qanalysis() builds them in.
  labelled <- !is.null(names(qv)) && all(grepl("^q_[0-9]+$", names(qv)))
  q <- if (labelled) {
    as.integer(sub("^q_", "", names(qv)))
  } else {
    rev(seq_along(qv)) - 1L
  }
  out <- data.frame(q = q, components = as.integer(qv),
                    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  .ho_top(out, top)
}

