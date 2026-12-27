# ---- Simplicial-complex constructor and verbs ----
#
# simplicial(), hg_homology(), hg_landscape(), hg_bottleneck(), hg_betti(),
# hg_euler(), hg_qanalysis() and hg_degree() compute nothing new: each calls
# the Nestimate estimator and returns its result unchanged, so every number
# is Nestimate's (identity asserted in tests/testthat/test-simplicial_wrappers.R).
# simplicial() adds one thing: an independent check of the clique complex it
# returns (igraph's clique enumeration and the Euler-Poincare identity),
# surfaced as a classed warning, never a silent pass.

#' Construct a simplicial complex
#'
#' Constructs a simplicial complex from a hypergraph, sequences, a
#' network, a memory network, distances or points. The construction
#' method determines which sets of nodes form simplices. Every face of
#' every simplex is included.
#'
#' **Window complex**
#'
#' With `type = "window"`, simplices represent the co-occurrence of
#' actions within windows of consecutive actions in a sequence.
#' Each window contains `window` consecutive actions and is represented
#' by the set of its distinct actions. A set that occurs in at least
#' `min_count` windows forms a simplex together with all its subsets.
#' The maximum possible simplex dimension is `window - 1`.
#'
#' **Hypergraph complex**
#'
#' With `type = "hypergraph"` (the default for hypergraphs), the
#' simplicial complex is the simplicial closure of the hypergraph.
#' Each distinct set of nodes contained in a hyperedge forms a simplex
#' together with all its subsets. Consequently, a set of nodes can
#' form a simplex only if some hyperedge contains all its nodes.
#' In contrast, a clique complex constructed from the corresponding
#' pairwise network can also include sets whose pairs all occur
#' together but which are not contained in any single hyperedge.
#'
#' The count of a set is the number of hyperedges containing exactly
#' that set of nodes. For a hypergraph constructed with
#' [hypergraph_window()], this is the number of corresponding windows.
#' Only sets with a count of at least `min_count` are retained.
#' In both hypergraph and window complexes, the count assigned to a
#' simplex is the largest count among the retained sets containing it.
#' These counts define the filtration used by [hg_homology()].
#'
#' **Statistical validation of window complexes**
#'
#' With `validate = TRUE`, statistical validation replaces the
#' minimum count threshold. A set of actions is retained if its
#' observed co-occurrence frequency is significantly greater than
#' expected under the specified null model.
#'
#' The following null models are available:
#'
#' - `"swap"` (default): randomizes the assignments of actions to
#'   windows using checkerboard swaps. Randomization preserves the
#'   number of distinct actions in each window and the number of
#'   windows containing each action, but changes which actions occur
#'   together. The p-value is the proportion of randomized datasets
#'   in which the set occurs at least as often as observed, including
#'   the observed dataset itself in the calculation. A total of
#'   `n_null` randomized datasets is generated.
#' - `"hypergeometric"`: uses a statistically validated hypergraph
#'   model. A set of n actions is tested using only windows containing
#'   exactly n distinct actions. The model assumes that each action
#'   occurs in these windows independently of the other actions and
#'   provides an exact p-value.
#'
#' The hypergeometric model does not account for the constraint that
#' each window contains exactly n distinct actions. It is suitable
#' for sparse co-occurrence data, where most possible sets of actions
#' are rare or absent and the expected count of each set is less than
#' one, such as data on many actors meeting in small groups.
#' For dense co-occurrence data, such as a small number of actions
#' that frequently occur together, the model expects more
#' co-occurrence than the windows can hold and validates few sets. If the median expected count
#' of the tested sets of a given size is at least one, the warning
#' `hypergraphs_dense_cooccurrence` is issued.
#'
#' For both null models, p-values are adjusted separately for each
#' set size using the Benjamini-Hochberg procedure, with the number
#' of all possible sets of that size used for the correction.
#' A set is retained if its adjusted p-value is at most `alpha`.
#' All faces of retained sets are included, and every action is
#' retained as a vertex regardless of the validation results.
#' Use `hg_get(x, what = "validation")` to retrieve the test results.
#'
#' **Clique complex**
#'
#' With `type = "clique"`, every clique in the thresholded network
#' forms a simplex. The resulting complex is also known as a flag
#' complex.
#'
#' For directed networks, `direction` determines how the network is
#' converted to an undirected network. With `direction = "either"`
#' (default), two nodes are connected if the larger of their two
#' edge weights reaches `threshold`. With `direction = "both"`,
#' both edge weights must reach the threshold.
#'
#' The latter rule produces the same cliques as `tna::cliques()`
#' with the same threshold: cliques of size three correspond to
#' triangles, cliques of size four to tetrahedra, and so on.
#'
#' When sequences are supplied instead of a network, the clique
#' complex is constructed from their transition network, using the
#' relative transition probabilities estimated by the tna family
#' of functions.
#'
#' By default (`verify = TRUE`), the resulting clique complex is
#' checked in two ways:
#'
#' - If igraph is installed, the simplices are compared with the
#'   cliques enumerated by igraph for the same thresholded network.
#' - The Euler characteristic calculated from the face counts is
#'   compared with the alternating sum of the Betti numbers
#'   (the Euler-Poincare identity).
#'
#' If either check fails, the warning
#' `hypergraphs_simplicial_unverified` is issued. The complex is
#' returned regardless of the outcome of the checks.
#'
#' **Pathway complex**
#'
#' With `type = "pathway"`, simplices are constructed from the
#' higher-order pathways of a memory network.
#'
#' **Vietoris-Rips complex**
#'
#' With `type = "vr"` (or `"rips"`), a Vietoris-Rips complex is
#' constructed from a distance matrix. Alternatively, distances
#' can be calculated from the coordinates of a set of points.
#'
#' @param x Input data. The supported inputs depend on `type`:
#'   - `"hypergraph"`: a hypergraph constructed with [hypergraph()].
#'   - `"window"`: sequences in any of the formats described in
#'     [sequence-input].
#'   - `"clique"`: a square weighted matrix, a network object
#'     containing such a matrix (`netobject` or `tna`), or sequences.
#'   - `"pathway"`: a memory network constructed with [hon()],
#'     [hypa()] on sequences or [mogen()], or a `netobject` or `tna`
#'     object containing sequence data.
#'   - `"vr"` or `"rips"`: a distance matrix, a `dist` object or
#'     point coordinates.
#'
#'   Supply point coordinates as a non-square table or matrix with
#'   one row per point and one numeric column per coordinate, or as
#'   a data frame of numeric coordinates. The data frame may contain
#'   one character column specifying the point names. Euclidean
#'   distances are calculated from the coordinates. A square numeric
#'   matrix is interpreted as a distance matrix.
#'
#'   For the `plot()` method, a `simplicial_complex` object.
#' @param type Character string specifying the construction or
#'   plotting method.
#'
#'   For `simplicial()`:
#'   - `"clique"`: clique complex (default for networks and sequences).
#'   - `"hypergraph"`: simplicial closure of a hypergraph (default
#'     for hypergraphs).
#'   - `"window"`: window complex.
#'   - `"pathway"`: pathway complex.
#'   - `"vr"` or `"rips"`: Vietoris-Rips complex.
#'
#'   Arguments specifying columns in long-format event data apply
#'   to `"window"` and to `"clique"` when constructed from sequences.
#'
#'   For `plot()`:
#'   - `"simplices"` (default): plot the maximal simplices.
#'   - `"summary"`: plot face counts, Betti numbers and simplicial
#'     degrees.
#'
#'   The `dismantled` and `top` arguments apply only to
#'   `type = "simplices"`.
#' @param window For `type = "window"`, the number of consecutive
#'   actions in each window. Defaults to `3`.
#' @param min_count For `type = "window"`, the minimum number of
#'   windows in which a set of actions must occur to form a simplex.
#'   Ignored when `validate = TRUE`. For `type = "hypergraph"`, the
#'   minimum number of hyperedges containing exactly a given set of
#'   nodes for that set to form a simplex. Defaults to `1`.
#' @param validate Logical. For `type = "window"`, whether to use
#'   statistical validation instead of a minimum count threshold.
#'   See Details. Defaults to `FALSE`.
#' @param alpha For `validate = TRUE`, the false discovery rate.
#'   Defaults to `0.05`.
#' @param null For `validate = TRUE`, the null model used for
#'   statistical validation: `"swap"` (default) or
#'   `"hypergeometric"`. See Details.
#' @param n_null For `null = "swap"`, the number of randomized
#'   datasets. The smallest attainable p-value is
#'   `1 / (n_null + 1)`. For a set to be validated on its own,
#'   this value must not exceed `alpha` divided by the number of
#'   possible sets of the same size.
#'
#'   If `NULL` (default), the smallest number of randomized
#'   datasets satisfying this requirement for every set size is
#'   used, with a minimum of 999. If the supplied value does not
#'   satisfy this requirement, the warning
#'   `hypergraphs_low_resolution` is issued, indicating the
#'   required value.
#' @param seed For `null = "swap"`, a random seed for the
#'   randomization. The seed is applied locally, and the global
#'   random state is restored afterwards. If `NULL` (default),
#'   the current random state is used.
#' @inheritParams hon
#' @param threshold For `type = "clique"`, the minimum absolute
#'   edge weight required to retain an edge. Defaults to `0`,
#'   retaining all non-zero edges.
#' @param direction For `type = "clique"` with a directed network,
#'   the rule for converting directed edges to undirected edges.
#'   With `"either"` (default), the larger of the two edge weights
#'   must reach `threshold`. With `"both"`, both edge weights must
#'   reach `threshold`, as in `tna::cliques()`.
#' @param max_dim Integer. Maximum simplex dimension, where a
#'   k-dimensional simplex contains k + 1 nodes. Defaults to `10`.
#' @param max_pathways For `type = "pathway"`, the maximum number
#'   of pathways to retain, ranked by count for HON or by ratio
#'   for HYPA. If `NULL`, all pathways are retained.
#' @param anomaly For a HYPA pathway complex, the types of
#'   pathways to retain: `"all"` (default), `"over"` or `"under"`.
#' @param max_scale For `type = "vr"`, the maximum edge length.
#'   If `NULL`, the largest distance is used.
#' @param verify Logical. Whether to check the resulting clique
#'   complex as described in Details. For a hypergraph complex,
#'   only the Euler-Poincare identity is checked. Defaults to
#'   `TRUE`. Set to `FALSE` to skip verification for very large
#'   complexes.
#' @param ... Additional arguments. For `simplicial()`, these
#'   arguments apply only to `type = "pathway"` when `x` is a
#'   `netobject` or `tna` object containing sequences. Omit these
#'   arguments when supplying an already fitted memory network.
#'   For arguments to [hg_get()], see
#'   [hg_get.simplicial_complex()].
#'
#'   **Pathway construction**
#'
#'   \describe{
#'     \item{`method`}{Memory network model to fit before extracting
#'       pathways: `"hon"` (default), `"hypa"` or `"mogen"`.}
#'     \item{`max_order`}{Maximum order considered when fitting
#'       HON or MOGen. Defaults to `5`.}
#'     \item{`min_freq`}{Minimum transition frequency for HON.
#'       Defaults to `1`.}
#'     \item{`collapse_repeats`}{Logical. Whether to combine
#'       consecutive identical states before fitting HON.
#'       Defaults to `FALSE`.}
#'     \item{`order`}{Path order for HYPA. Defaults to `2`.
#'       Use this argument instead of the deprecated `k`.}
#'     \item{`p_adjust`}{Multiple testing correction method for
#'       HYPA. Defaults to `"none"`. To specify custom values of
#'       `alpha` or `min_count`, fit the model with [hypa()] first
#'       and supply the fitted model as `x`.}
#'     \item{`criterion`}{Order selection criterion for MOGen:
#'       `"aic"` (default), `"bic"` or `"lrt"`.}
#'     \item{`lrt_alpha`}{Significance level for the MOGen
#'       likelihood-ratio test. Defaults to `0.01`.}
#'     \item{`dof`}{Method for calculating degrees of freedom:
#'       possible paths (`"paths"`, default) or observed
#'       transitions (`"observed"`).}
#'   }
#'
#'   **Plotting a complex**
#'
#'   \describe{
#'     \item{`combined`}{Logical. With `type = "summary"`, whether
#'       to combine the panels into a single plot (`TRUE`, default)
#'       or return separate ggplot objects (`FALSE`).}
#'     \item{`ncol`}{Number of columns when plotting dismantled
#'       simplices. Determined automatically by default.}
#'     \item{`layout`}{Node layout for plotting simplices.
#'       Defaults to `"circle"`.}
#'     \item{`node_size`}{Node size in simplex plots. Defaults to
#'       `22`, or `12` when there are more than 12 nodes.}
#'     \item{`label_size`}{Node label size. Defaults to `5`, or
#'       `3.2` when there are more than 12 nodes.}
#'     \item{`blob_colors`}{Fill colors for the plotted simplices.}
#'     \item{`title`}{Custom plot title, replacing the default title
#'       indicating the number of maximal simplices displayed.
#'       See [cograph::plot_simplicial()] for additional styling
#'       arguments.}
#'   }
#' @return `simplicial()` returns a `simplicial_complex` object.
#'   Use [hg_get()] to retrieve its components:
#'
#'   - `"simplices"` (default): one row per simplex.
#'   - `"f_vector"`: face counts by dimension.
#'   - `"degree"`: simplicial degree of each node.
#'   - `"validation"`: one row per tested set of actions, available
#'     for statistically validated window complexes.
#'   - `"betti"`: Betti numbers calculated with rational
#'     coefficients, as in [hg_betti()].
#'
#'   With `type = "simplices"`, the `plot()` method displays the
#'   maximal simplices, that is, simplices not contained in any
#'   larger simplex, as regions surrounding their nodes. Plotting
#'   is performed by `cograph::plot_simplicial()`, whose additional
#'   arguments can be supplied through `...`.
#'
#'   Simplices are displayed in decreasing order of size. Within
#'   each size, their order depends on the construction method:
#'
#'   - Validated window complexes: decreasing validation z-score.
#'   - Other window complexes: decreasing frequency.
#'   - Vietoris-Rips complexes: closest simplices first.
#'   - Other complexes: by node names.
#'
#'   When plotting dismantled simplices, the return value is a
#'   gtable object if gridExtra is installed and a list of ggplot
#'   objects otherwise.
#'
#'   With `type = "summary"`, the `plot()` method produces four
#'   panels showing the face counts by dimension, Betti numbers,
#'   simplicial degree of each node, and simplicial degree of each
#'   node by dimension. The combined plot requires gridExtra.
#'   Set `combined = FALSE` to return the four ggplot objects
#'   separately without requiring gridExtra.
#' @seealso [hg_betti()], [hg_euler()], [hg_qanalysis()], [hg_homology()]
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' sc <- simplicial(adj)
#' hg_get(sc)
#' hg_get(sc, what = "f_vector")
#' hg_get(sc, what = "simplices", dimension = 1)
#' panels <- plot(sc, type = "summary", combined = FALSE)
#' @export
simplicial <- function(x, type = "clique", threshold = 0, max_dim = 10L,
                       max_pathways = NULL,
                       anomaly = c("all", "over", "under"),
                       max_scale = NULL, verify = TRUE,
                       direction = c("either", "both"),
                       window = 3L, min_count = 1L, validate = FALSE,
                       alpha = 0.05, null = c("swap", "hypergeometric"),
                       n_null = NULL, seed = NULL, action = NULL,
                       actor = NULL, time = NULL, session = NULL,
                       time_threshold = 900, timezone = "UTC", ...) {
  # a hypergraph is closed under subsets unless another type is asked for
  if (missing(type) && inherits(x, "net_hg")) type <- "hypergraph"
  x <- .sc_logical_network(x)
  type <- .sc_choice(type, c("clique", "window", "pathway", "vr", "rips",
                             "hypergraph"), "type")
  # an argument the chosen type does not read is refused, never ignored
  .sc_refuse_args(names(match.call(expand.dots = FALSE))[-1L], type,
                  validate = validate, null = null)
  .sc_flag(verify, "verify")
  direction <- .sc_choice(direction, c("either", "both"), "direction")
  if (identical(type, "clique")) {
    .ho_check_number(threshold, "threshold", min = 0)
  }
  if (!identical(type, "window")) {
    .ho_check_count(max_dim, "max_dim", min = 0)
  }
  if (identical(type, "pathway")) {
    anomaly <- .sc_choice(anomaly, c("all", "over", "under"), "anomaly")
    if (!is.null(max_pathways)) {
      .ho_check_count(max_pathways, "max_pathways", min = 0)
    }
    if (inherits(x, "net_mogen") && isTRUE(x$optimal_order < 1)) {
      .thg_bad_input(paste0(
        "the multi-order model selected order 0: the states are independent ",
        "and there are no pathways to build a complex from"))
    }
    if (!inherits(x, c("net_hon", "net_hypa", "net_mogen", "tna",
                       "netobject"))) {
      .thg_bad_input(paste0("For type = \"pathway\", `x` must be a net_hon, ",
                            "net_hypa, net_mogen, tna, or netobject."))
    }
  }
  if (type %in% c("vr", "rips") && !is.null(max_scale)) {
    .ho_check_number(max_scale, "max_scale", min = 0)
  }
  if (identical(type, "clique") && .sc_is_sequence_input(x, action)) {
    # sequences: the relative transition network, as the tna family
    # estimates it from the same sequences
    x <- Nestimate::build_network(
      .ho_sequence_input(x, action = action, actor = actor, time = time,
                         session = session, time_threshold = time_threshold,
                         timezone = timezone, lists = "wide",
                         models = "decode"),
      method = "relative")
  }
  if (identical(direction, "both") && identical(type, "clique")) {
    # a pair counts only when both directed weights reach the threshold:
    # the smaller of the two absolute weights must reach it
    w <- abs(.sc_weight_matrix(x))
    x <- pmin(w, t(w))
  }
  if (identical(type, "hypergraph")) {
    if (!inherits(x, "net_hg")) {
      .thg_bad_input(paste0("For type = \"hypergraph\", `x` must be a ",
                            "hypergraph from hypergraph()."))
    }
    sc <- .sc_from_hypergraph(x, min_count = min_count, max_dim = max_dim)
    if (verify) .sc_verify(sc, NULL, threshold = 0, max_dim = max_dim)
    return(structure(sc, class = c("hypergraphs_simplicial", class(sc))))
  }
  if (identical(type, "window")) {
    sc <- .sc_from_windows(x, window = window, min_count = min_count,
                           validate = validate, alpha = alpha,
                           null = .sc_choice(null, c("swap", "hypergeometric"), "null"),
                           n_null = n_null,
                           seed = seed,
                           max_dim = max_dim, action = action, actor = actor,
                           time = time, session = session,
                           time_threshold = time_threshold,
                           timezone = timezone)
    return(structure(sc, class = c("hypergraphs_simplicial", class(sc))))
  }
  if (type %in% c("vr", "rips")) x <- .sc_distances(x)
  if (type %in% c("clique", "vr", "rips")) .sc_check_complete(x)
  sc <- Nestimate::build_simplicial(x, type = type, threshold = threshold,
                                    max_dim = max_dim,
                                    max_pathways = max_pathways,
                                    anomaly = anomaly, max_scale = max_scale,
                                    ...)
  if (verify && identical(sc$type, "clique")) {
    .sc_verify(sc, x, threshold = threshold, max_dim = max_dim)
  }
  # one added class, so plot() shows the simplices through cograph
  structure(sc, class = c("hypergraphs_simplicial", class(sc)))
}

#' @rdname simplicial
#' @param y Unused.
#' @param dismantled For `plot()`: `TRUE` plots each maximal simplex in its
#'   own panel; `FALSE` (default) plots them together on one layout.
#' @param top For `plot()`: the number of maximal simplices to draw, in the
#'   order described under Value. `NULL` (default) plots all of them.
#' @export
plot.hypergraphs_simplicial <- function(x, y, dismantled = FALSE, top = NULL,
                                      type = c("simplices", "summary"),
                                      ...) {
  type <- .sc_choice(type, c("simplices", "summary"), "type")
  if (identical(type, "summary")) {
    if (!isFALSE(dismantled) || !is.null(top)) {
      .thg_bad_input(
        "`dismantled` and `top` apply to `type = \"simplices\"` only")
    }
    # the summary is the plot of the underlying simplicial_complex
    plain <- structure(x, class = setdiff(class(x), "hypergraphs_simplicial"))
    return(plot(plain, ...))
  }
  .sc_flag(dismantled, "dismantled")
  if (!is.null(top)) top <- .ho_check_count(top, "top")
  facets <- .sc_facets(x)
  if (length(facets) == 0L) {
    .thg_bad_input("the complex has no simplex of two or more nodes to plot")
  }
  shown <- if (is.null(top)) length(facets) else min(top, length(facets))
  args <- list(
    pathways = facets, ordered = FALSE, max_pathways = NULL,
    pathway_index = seq_len(shown), dismantled = dismantled,
    title = sprintf("%d of %d maximal simplices", shown, length(facets)),
    # the theme of the pairwise networks: pale nodes, a faint ring, dark
    # labels on a white halo
    node_color = "#B3DDF5", ring_color = "#9CCBEA", label_color = "#1A1A1A",
    label_halo = TRUE, label_halo_color = "white",
    blob_colors = rep_len(.thg_okabe_ito, shown))
  # many nodes on one circle sit close together; smaller nodes keep the
  # neighbours apart
  n_drawn <- length(unique(unlist(utils::head(facets, shown))))
  if (n_drawn > 12L) {
    args$node_size <- 12
    args$label_size <- 3.2
  }
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(cograph::plot_simplicial, args)
}

# The maximal simplices (facets) of a complex with two or more nodes, as
# vectors of node names: the simplices no other simplex contains. Order:
# by size, largest first; within a size, for a validated window complex by
# the z of its test (largest first, the z-score, not the adjusted p-value),
# for a window complex by its count, for a Vietoris-Rips complex by the
# scale at which it enters (closest first); ties and other complexes by
# name.
.sc_facets <- function(x) {
  simplices <- lapply(x$simplices, sort)
  sizes <- lengths(simplices)
  keys <- vapply(simplices, paste, character(1L), collapse = ",")
  # a simplex is a face of another exactly when the other contains it; a
  # face of one more node suffices, since faces of faces are faces
  covered <- unique(unlist(lapply(simplices[sizes >= 2L], \(s) {
    vapply(seq_along(s), \(i) paste(s[-i], collapse = ","), character(1L))
  })))
  maximal <- which(sizes >= 2L & !keys %in% covered)
  names_of <- lapply(simplices[maximal], \(s) x$nodes[s])
  labels <- vapply(names_of, paste, character(1L), collapse = ", ")
  strength <- if (!is.null(x$validation)) {
    x$validation$z[match(labels, x$validation$members)]
  } else if (!is.null(x$count)) {
    x$count[maximal]
  } else if (identical(x$type, "vr") && !is.null(x$filtration)) {
    -x$filtration[maximal]
  } else {
    rep(0, length(maximal))
  }
  strength[is.na(strength)] <- -Inf
  names_of[.ho_order(-sizes[maximal], -strength, labels)]
}

#' @rdname simplicial
#' @export
hg_get.hypergraphs_simplicial <- function(x, ...) NextMethod()

#' @rdname result-summary
#' @export
summary.hypergraphs_simplicial <- function(object, ...) .ho_summary(object)

#' @rdname simplicial
#' @param n Number of rows of the default table to print. Default `10`.
#' @export
print.hypergraphs_simplicial <- function(x, n = 10L, ...) {
  betti <- .sc_betti_as_built(x)
  kind <- switch(x$type %||% "",
    window = if (is.null(x$validation)) {
      sprintf("Window co-occurrence complex (window = %d, min_count = %d)",
              x$window, x$min_count)
    } else {
      sprintf(paste0("Validated window co-occurrence complex (window = %d, ",
                     "%s, FDR alpha = %s): %d of %d sets of actions ",
                     "validated"),
              x$window,
              if (identical(x$null, "swap")) {
                sprintf("swap null, %d shuffles", x$n_null)
              } else {
                "hypergeometric null"
              },
              format(x$alpha), sum(x$validation$significant),
              nrow(x$validation))
    },
    hypergraph = sprintf("Simplicial closure of a hypergraph (min_count = %d)",
                         x$min_count),
    clique = "Clique complex",
    vr = "Vietoris-Rips complex",
    pathway = "Pathway complex",
    "Simplicial complex")
  .ho_cat(kind, "\n", sep = "")
  .ho_cat(sprintf("  %s, %s, dimension %d; f-vector (%s); Betti (%s)\n",
                  .ho_n(x$n_nodes, "node"),
                  .ho_n(x$n_simplices, "simplex", "simplices"), x$dimension,
                  paste(x$f_vector, collapse = ", "),
                  paste(betti, collapse = ", ")))
  if (isTRUE(x$truncated)) {
    .ho_cat(sprintf(paste0(
          "  max_dim = %d cut a larger clique: the last Betti number counts ",
          "cycles that larger simplices would fill\n"), x$dimension))
  }
  .ho_print_table(x, n)
  invisible(x)
}

# Betti numbers of a complex exactly as it was built. Nestimate warns
# (`nestimate_truncated_complex`) when `max_dim` cut a larger clique, because
# the top number then over-counts the homology of the full clique complex.
# The internal checks and the print method read the complex as built, which
# that number describes exactly, so only that one diagnosed class is muffled
# here; hg_betti() passes it on to the user.
#' @noRd
.sc_betti_as_built <- function(sc) {
  withCallingHandlers(
    Nestimate::betti_numbers(sc),
    nestimate_truncated_complex = function(w) invokeRestart("muffleWarning")
  )
}

#' Check a clique complex against igraph and Euler-Poincare
#'
#' @param sc The `simplicial_complex` just built.
#' @param x The input it was built from.
#' @param threshold,max_dim The construction arguments.
#' @return `NULL`, invisibly; raises the warning
#'   `hypergraphs_simplicial_unverified` when a check fails.
#' @noRd
.sc_verify <- function(sc, x, threshold, max_dim) {
  problems <- character(0)
  f <- as.integer(sc$f_vector)
  betti <- as.integer(.sc_betti_as_built(sc))
  euler_faces <- sum((-1L)^(seq_along(f) - 1L) * f)
  euler_betti <- sum((-1L)^(seq_along(betti) - 1L) * betti)
  if (euler_faces != euler_betti) {
    problems <- c(problems, sprintf(
      "the Euler characteristic from the face counts (%d) differs from the alternating Betti sum (%d)",
      euler_faces, euler_betti))
  }
  mat <- if (is.matrix(x)) x else x$weights
  if (requireNamespace("igraph", quietly = TRUE) && is.matrix(mat) &&
      is.numeric(mat)) {
    weights <- abs(mat)
    diag(weights) <- 0
    weights <- pmax(weights, t(weights))
    adj <- weights > 0 & weights >= threshold
    g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected",
                                             diag = FALSE)
    cliques <- igraph::cliques(g, max = as.integer(max_dim) + 1L)
    ours <- .ho_sort(vapply(sc$simplices, function(s) {
      paste(.ho_sort(as.integer(s)), collapse = ",")
    }, character(1L)))
    theirs <- .ho_sort(vapply(cliques, function(cl) {
      paste(.ho_sort(as.integer(cl)), collapse = ",")
    }, character(1L)))
    if (!identical(ours, theirs)) {
      problems <- c(problems, sprintf(
        "its %d simplices are not igraph's %d cliques of the thresholded graph",
        length(ours), length(theirs)))
    }
  }
  if (length(problems)) {
    warning(warningCondition(
      paste0("simplicial(): the clique complex failed verification: ",
             paste(problems, collapse = "; "), "."),
      class = "hypergraphs_simplicial_unverified", call = NULL))
  }
  invisible(NULL)
}

#' Persistent homology of a weighted network or distance matrix
#'
#' Computes persistent homology for a weighted clique filtration of a
#' similarity matrix (`type = "clique"`), adding the strongest edges first,
#' or a Vietoris-Rips filtration of a distance matrix (`type = "vr"`).
#' Homology classes, such as connected components, loops, and voids, are
#' tracked throughout the filtration. Birth and death simplices are paired
#' by exact boundary matrix reduction over Z/2.
#'
#' @param x A square matrix; a network object containing such a matrix
#'   (`netobject` or `tna`); a set of points for `type = "vr"` (see
#'   [simplicial()]); a `simplicial_complex` constructed with
#'   `type = "vr"`; a window complex constructed with
#'   `simplicial(type = "window")`; or the simplicial closure of a
#'   hypergraph constructed with `simplicial(type = "hypergraph")`.
#'   For a Vietoris-Rips complex, the stored filtration is used unchanged.
#'
#'   For a window complex, a count filtration is used. At threshold `t`,
#'   the complex contains all sets of actions observed in at least `t`
#'   windows and their faces. A homology class is born at the count at
#'   which it first appears and dies at a lower count. The `birth` and
#'   `death` values in the persistence diagram and the `threshold` values
#'   in the Betti curves are therefore counts. The `n_steps` argument is
#'   ignored because every observed count is used as a threshold.
#'   As in clique mode, essential classes (those that never die) have
#'   `death = 0` and `persistence = birth`. Every row of the Betti curve,
#'   including the last, counts the homology classes over Z/2 that are
#'   alive at the corresponding threshold in the complex truncated at
#'   `max_dim`.
#'
#'   The count filtration for a hypergraph closure is defined in the same
#'   way, using hyperedge counts instead of window counts.
#' @param n_steps Number of grid points used to report the Betti curves.
#'   Defaults to `20`. The persistence diagram is computed exactly,
#'   independently of this argument.
#' @param max_dim Maximum simplex dimension to include. Defaults to `3`.
#' @param type Filtration type: `"clique"` (the default) or `"vr"`
#'   (equivalently, `"rips"`).
#' @param max_scale Maximum edge length admitted to the Vietoris-Rips
#'   filtration (`type = "vr"`). If `NULL`, the largest distance is used.
#' @return A `persistent_homology` object. Use [hg_get()] to extract the
#'   persistence diagram (`what = "persistence"`, the default) or the
#'   Betti curves (`what = "betti"`).
#' @seealso [hg_landscape()], [hg_bottleneck()], [hg_wasserstein()]
#' @examples
#' set.seed(1)
#' w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
#' w <- (w + t(w)) / 2
#' diag(w) <- 0
#' ph <- hg_homology(w, n_steps = 10)
#' hg_get(ph, sort_by = "persistence")
#' @export
hg_homology <- function(x, n_steps = 20L, max_dim = 3L, type = "clique",
                        max_scale = NULL) {
  # "rips" is the alias simplicial() accepts; the estimator knows "vr"
  type <- .sc_choice(type, c("clique", "vr", "rips"), "type")
  if (identical(type, "rips")) type <- "vr"
  .ho_check_count(n_steps, "n_steps")
  .ho_check_count(max_dim, "max_dim", min = 0)
  if (!is.null(max_scale)) .ho_check_number(max_scale, "max_scale", min = 0)
  if (inherits(x, "simplicial_complex") &&
      isTRUE(x$type %in% c("window", "hypergraph"))) {
    return(.ho_result(.ph_window(x, max_dim = max_dim)))
  }
  if (inherits(x, "simplicial_complex") && !identical(x$type, "vr")) {
    .thg_bad_input(sprintf(paste0(
      "hg_homology() takes a complex built with simplicial(type = \"vr\"), ",
      "simplicial(type = \"window\") or from a hypergraph, not a %s ",
      "complex; pass the network or distances it was built from"),
      x$type %||% "plain"))
  }
  x <- .sc_logical_network(x)
  if (type %in% c("vr", "rips")) x <- .sc_distances(x)
  .sc_check_complete(x)
  .ho_result(Nestimate::persistent_homology(x, n_steps = n_steps,
                                            max_dim = max_dim, type = type,
                                            max_scale = max_scale))
}

#' Persistence landscape of a persistence diagram
#'
#' Computes the persistence landscape for a selected homology dimension.
#' Each birth-death pair \eqn{(b, d)} defines a tent function
#' \eqn{\max(0, \min(t - b, d - t))}. At each filtration value \eqn{t},
#' the k-th landscape level is the k-th largest value of these functions.
#' Essential classes (those that never die) are excluded.
#'
#' @param ph An object returned by [hg_homology()] or a data frame with
#'   columns `dimension`, `birth`, and `death`.
#' @param k_max Maximum landscape level to compute. Defaults to `5`.
#' @param dimension Homology dimension to use. Defaults to `1`.
#' @param t_grid Numeric vector of evaluation points. If `NULL`, a grid
#'   of 200 points spanning the birth-death pairs is used.
#' @return A `persistence_landscape` object. Use [hg_get()] with
#'   `what = "landscape"` to extract the landscape, with one row per
#'   landscape level and grid point.
#' @seealso [hg_homology()]
#' @examples
#' set.seed(1)
#' w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
#' w <- (w + t(w)) / 2
#' diag(w) <- 0
#' pl <- hg_landscape(hg_homology(w, n_steps = 10), dimension = 0)
#' hg_get(pl, k = 1, top = 5)
#' @export
hg_landscape <- function(ph, k_max = 5L, dimension = 1L, t_grid = NULL) {
  .ph_check_input(ph, "ph")
  .ph_check_diagram(.ph_as_diagram(ph), "ph")
  .ho_check_count(k_max, "k_max")
  .ho_check_count(dimension, "dimension", min = 0)
  if (!is.null(t_grid) &&
      !(is.numeric(t_grid) && length(t_grid) >= 1L && all(is.finite(t_grid)))) {
    .thg_bad_input("`t_grid` must be NULL or a vector of finite numbers")
  }
  .ho_result(Nestimate::persistence_landscape(.ho_unresult(ph),
                                              k_max = k_max,
                                              dimension = dimension,
                                              t_grid = t_grid))
}

#' Bottleneck distance between persistence diagrams
#'
#' Computes the bottleneck distance between two persistence diagrams.
#' The distance is the minimum possible maximum displacement among all
#' matchings between the diagrams, allowing points to be matched to the
#' diagonal. Essential classes can be matched only to other essential
#' classes. The distance is `Inf` in any dimension in which the diagrams
#' contain different numbers of essential classes.
#'
#' A class is treated as essential if its death value is `Inf` or `0`,
#' regardless of whether the input is an object returned by [hg_homology()]
#' or a data frame. In contrast, [hg_wasserstein()] treats only
#' `death = Inf` as essential in data frame inputs and interprets
#' `death = 0` as a finite death. The two functions may therefore treat
#' classes with zero death values differently when given data frames.
#'
#' @param d1,d2 Objects returned by [hg_homology()] or data frames with
#'   columns `dimension`, `birth`, and `death`. Other inputs raise a
#'   `hypergraphs_bad_input` error.
#' @param dimension Integer vector specifying the homology dimensions
#'   to compare. If `NULL`, all dimensions present in either diagram
#'   are compared.
#' @param tol Binary search tolerance, relative to the largest finite
#'   birth or death value in either diagram. Defaults to
#'   `.Machine$double.eps^0.5`.
#' @return A named numeric vector containing one bottleneck distance per
#'   homology dimension. Each element is named `"dim_<k>"`, where `k`
#'   is the dimension.
#' @seealso [hg_wasserstein()]
#' @examples
#' d1 <- data.frame(dimension = 0L, birth = 0, death = 2)
#' d2 <- data.frame(dimension = 0L, birth = 0, death = 3)
#' hg_bottleneck(d1, d2)
#' @export
hg_bottleneck <- function(d1, d2, dimension = NULL,
                          tol = .Machine$double.eps^0.5) {
  .ph_check_input(d1, "d1")
  .ph_check_input(d2, "d2")
  .ph_check_dimension(dimension)
  if (!(is.numeric(tol) && length(tol) == 1L && is.finite(tol) && tol > 0)) {
    .thg_bad_input("`tol` must be one finite number > 0")
  }
  df1 <- .ph_as_diagram(d1)
  df2 <- .ph_as_diagram(d2)
  .ph_check_diagram(df1, "d1")
  .ph_check_diagram(df2, "d2")
  # `tol` is the precision of the search relative to the scale of the
  # diagrams: they are compared in units of their largest finite coordinate,
  # so a diagram at scale 1e-7 is as exact as one at 1. Rescaling keeps the
  # marks of essential classes (Inf, or 0 in clique mode).
  finite <- c(df1$birth, df2$birth, df1$death, df2$death)
  finite <- abs(finite[is.finite(finite)])
  largest <- if (length(finite)) max(finite) else 1
  # coordinates of ordinary size are left as they are; others are brought
  # near 1 by a power of two, which changes no digit of them
  scale <- if (largest > 0 && (largest < 1e-3 || largest > 1e3)) {
    2^round(log2(largest))
  } else {
    1
  }
  rescale <- function(d) {
    if (is.data.frame(d)) {
      d$birth <- d$birth / scale
      d$death <- d$death / scale
    } else {
      d$persistence$birth <- d$persistence$birth / scale
      d$persistence$death <- d$persistence$death / scale
    }
    d
  }
  d1 <- rescale(d1)
  d2 <- rescale(d2)
  scale * Nestimate::bottleneck_distance(d1, d2, dimension = dimension,
                                         tol = tol)
}

#' Betti numbers of a simplicial complex
#'
#' Computes the Betti numbers of a simplicial complex as the ranks of
#' its homology groups with rational coefficients. The zeroth Betti
#' number \eqn{\beta_0} counts connected components, the first
#' \eqn{\beta_1} counts independent loops, and the second
#' \eqn{\beta_2} counts independent voids.
#'
#' Unlike [hg_homology()], this function uses rational rather than Z/2
#' coefficients. The resulting Betti numbers agree for most complexes
#' but differ in the presence of torsion. For example, for the
#' six-vertex triangulation of the real projective plane (RP2),
#' `hg_betti()` returns `(1, 0, 0)`, whereas the final Betti numbers
#' obtained from [hg_homology()] are `(1, 1, 1)`. Use [hg_homology()]
#' to obtain Betti numbers over Z/2.
#'
#' @param sc A `simplicial_complex` object returned by [simplicial()].
#' @return A named integer vector of Betti numbers, with elements named
#'   `b0`, `b1`, and so on.
#' @seealso [hg_euler()], [hg_homology()]
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' hg_betti(simplicial(adj))
#' @export
hg_betti <- function(sc) {
  .sc_check_complex(sc)
  Nestimate::betti_numbers(sc)
}

#' Euler characteristic of a simplicial complex
#'
#' Computes the Euler characteristic as the alternating sum of the
#' numbers of simplices in each dimension:
#' \eqn{\chi = \sum_k (-1)^k f_k}, where \eqn{f_k} is the number of
#' k-dimensional simplices. By the Euler-Poincare theorem, this is also
#' equal to the alternating sum of the Betti numbers.
#'
#' @param sc A `simplicial_complex` object returned by [simplicial()].
#' @return A single integer giving the Euler characteristic.
#' @seealso [hg_betti()]
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' hg_euler(simplicial(adj))
#' @export
hg_euler <- function(sc) {
  .sc_check_complex(sc)
  Nestimate::euler_characteristic(sc)
}

#' Q-analysis of a simplicial complex
#'
#' Examines the connectivity of a simplicial complex at different
#' q-connectivity levels. Two maximal simplices are directly
#' q-connected if they share a face of dimension at least q.
#' The analysis determines the number of q-connected components at
#' each level and the highest level attained by each node.
#'
#' @param sc A `simplicial_complex` object returned by [simplicial()].
#' @return A `q_analysis` object. Use [hg_get()] to extract the number
#'   of q-connected components at each level (`what = "q_levels"`,
#'   the default) or the highest q-connectivity level of each node
#'   (`what = "nodes"`).
#' @seealso [simplicial()]
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' hg_get(hg_qanalysis(simplicial(adj)))
#' @export
hg_qanalysis <- function(sc) {
  .sc_check_complex(sc)
  .ho_result(Nestimate::q_analysis(sc))
}

#' Simplicial degree of nodes
#'
#' Count the number of simplices of each dimension that contain each node
#' of a simplicial complex.
#'
#' @param sc A `simplicial_complex` object returned by [simplicial()].
#' @param normalized Logical. If `TRUE`, divide each count by its maximum
#'   possible value. Defaults to `FALSE`.
#' @return A base `data.frame` with one row per node, ordered by decreasing
#'   connectivity. The columns are `node`, one column for each simplex
#'   dimension (`d0`, `d1`, ...), and `total`, which counts simplices of
#'   dimension one or higher. The same table can be obtained with
#'   `hg_get(sc, what = "degree")`.
#' @seealso [simplicial()]
#' @examples
#' adj <- matrix(c(0, 1, 1, 0,
#'                 1, 0, 1, 1,
#'                 1, 1, 0, 1,
#'                 0, 1, 1, 0), 4, 4,
#'               dimnames = list(letters[1:4], letters[1:4]))
#' hg_degree(simplicial(adj))
#' @export
hg_degree <- function(sc, normalized = FALSE) {
  .sc_degree_table(sc, normalized = normalized)
}

#' Simplicial degree table
#'
#' @param sc A `simplicial_complex`.
#' @param normalized Logical.
#' @return data.frame with default row names.
#' @noRd
.sc_degree_table <- function(sc, normalized = FALSE) {
  .sc_check_complex(sc)
  .sc_flag(normalized, "normalized")
  out <- Nestimate::simplicial_degree(sc, normalized = normalized)
  rownames(out) <- NULL
  out
}


# Co-occurrence complex of windows of consecutive actions: the distinct
# actions of each window form a set (hypergraph_window() collapses repeats
# and counts identical sets); sets seen in >= min_count windows are simplices,
# closed under subsets.
.sc_from_windows <- function(x, window, min_count, validate, alpha,
                             null = "swap", n_null = NULL, seed = NULL,
                             max_dim, action, actor, time, session,
                             time_threshold = 900, timezone = "UTC") {
  window <- .ho_check_count(window, "window", min = 2)
  .sc_flag(validate, "validate")
  if (!(is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) &&
        alpha > 0 && alpha < 1)) {
    .thg_bad_input("`alpha` must be a single number in (0, 1)")
  }
  min_count <- .ho_check_count(min_count, "min_count")
  # max_dim = 0 keeps the actions as vertices only; a negative dimension
  # has no simplices at all and is refused rather than read as 0
  max_dim <- .ho_check_count(max_dim, "max_dim", min = 0)
  if (!is.null(n_null)) n_null <- .ho_check_count(n_null, "n_null", min = 19)
  if (validate && min_count != 1) {
    .thg_bad_input(paste0("`min_count` is a count threshold and ",
                          "`validate = TRUE` replaces it; leave `min_count` ",
                          "at 1"))
  }
  data <- .ho_sequence_input(x, action = action, actor = actor, time = time,
                             session = session,
                             time_threshold = time_threshold,
                             timezone = timezone)
  wh <- hypergraph_window(data, window = as.integer(window))
  validation <- NULL
  if (validate) {
    if (!is.null(seed) && identical(null, "swap")) {
      old_seed <- if (exists(".Random.seed", envir = globalenv())) {
        get(".Random.seed", envir = globalenv())
      }
      on.exit({
        if (is.null(old_seed)) {
          rm(".Random.seed", envir = globalenv())
        } else {
          assign(".Random.seed", old_seed, envir = globalenv())
        }
      }, add = TRUE)
      set.seed(seed)
    }
    validation <- .sc_validate_windows(wh$hyperedges, wh$window_counts,
                                       wh$nodes, alpha, null = null,
                                       n_null = n_null)
    kept <- wh$hyperedges[validation$validated]
  } else {
    kept <- wh$hyperedges[wh$window_counts >= min_count]
  }
  kept_counts <- if (validate) wh$window_counts[validation$validated] else
    wh$window_counts[wh$window_counts >= min_count]
  sc <- .sc_closure(kept, kept_counts, wh$nodes, max_dim, "window")
  sc$window <- as.integer(window)
  sc$min_count <- as.integer(min_count)
  if (validate) {
    sc$validation <- validation$table
    sc$alpha <- alpha
    sc$null <- null
    sc$n_null <- validation$n_null
  }
  sc
}

# The simplicial closure of a family of node sets: every set becomes a
# simplex together with all its subsets (up to max_dim + 1 nodes), and every
# node is a vertex. `counts` is the number of observations of each set; the
# count of a simplex is the largest count of any set that contains it, the
# highest min_count at which it is present (the count filtration of Petri et
# al. 2013). Vertices enter that filtration at the top, since every node is
# a vertex at every min_count.
.sc_closure <- function(sets, counts, nodes, max_dim, type) {
  keys <- unique(unlist(lapply(sets, \(set) {
    set <- .ho_sort(set)
    sizes <- seq_len(min(length(set), max_dim + 1L))
    unlist(lapply(sizes, \(k) {
      combos <- utils::combn(length(set), k, simplify = FALSE)
      vapply(combos, \(i) paste(set[i], collapse = ","), character(1L))
    }))
  })))
  keys <- as.character(keys)
  simplices <- lapply(strsplit(keys, ",", fixed = TRUE), as.integer)
  dims <- lengths(simplices)
  simplices <- simplices[.ho_order(dims, keys)]
  sc <- .sc_make_complex(simplices, nodes, type)
  sc$count <- .sc_face_counts(sc$simplices, sets, counts, max_dim)
  sc$count[lengths(sc$simplices) == 1L] <- max(sc$count)
  # a set larger than max_dim + 1 nodes was cut: the top Betti number then
  # counts cycles that the missing simplices would fill
  sc$truncated <- any(lengths(sets) > max_dim + 1L)
  sc
}

# The simplicial closure of a hypergraph: its distinct hyperedges, each
# counted by the number of hyperedges holding exactly that set of nodes (by
# its window counts for a hypergraph_window()), kept when the count reaches
# min_count.
.sc_from_hypergraph <- function(x, min_count, max_dim) {
  .thg_check_hg(x)
  min_count <- .ho_check_count(min_count, "min_count")
  max_dim <- .ho_check_count(max_dim, "max_dim", min = 0)
  distinct <- .hg_distinct_sets(x)
  kept <- distinct$count >= min_count
  if (!any(kept)) {
    .thg_bad_input(sprintf(paste0(
      "no set of nodes occurs in %d or more hyperedges; the largest count ",
      "is %d"), min_count, as.integer(max(distinct$count))))
  }
  sc <- .sc_closure(distinct$sets[kept], distinct$count[kept], x$nodes,
                    max_dim, "hypergraph")
  sc$min_count <- as.integer(min_count)
  sc
}

.sc_face_counts <- function(simplices, sets, counts, max_dim) {
  if (length(sets) == 0L) return(numeric(length(simplices)))
  face_rows <- lapply(seq_along(sets), \(i) {
    set <- .ho_sort(sets[[i]])
    sizes <- seq_len(min(length(set), max_dim + 1L))
    keys <- unlist(lapply(sizes, \(k) {
      vapply(utils::combn(length(set), k, simplify = FALSE),
             \(j) paste(set[j], collapse = ","), character(1L))
    }))
    data.frame(key = keys, count = rep(counts[i], length(keys)),
               stringsAsFactors = FALSE)
  })
  faces <- do.call(rbind, face_rows)
  best <- tapply(faces$count, faces$key, max)
  simplex_keys <- vapply(simplices, \(s) paste(.ho_sort(s), collapse = ","),
                         character(1L))
  out <- as.numeric(best[simplex_keys])
  out[is.na(out)] <- 0
  out
}

# Persistent homology of a window complex over its count filtration: the
# complex at threshold t holds the simplices with count >= t, so classes are
# born at high counts and die at lower ones. Nestimate's reduction (over
# Z/2) runs on an ascending filtration, so it receives top - count, with top
# the largest count, and the intervals are mapped back to counts.
#
# The reduction is run in Nestimate's "vr" mode, which marks a class that
# never dies with death = Inf whatever its birth; in "clique" mode a class
# killed at the last step would carry the same death as one never killed.
# Back on the count scale an essential class gets the clique-mode
# convention of the persistent_homology class, death = 0 and persistence =
# birth (a count filtration is a descending similarity scale, and every
# finite death is the count of a kept set, at least 1), so hg_wasserstein(),
# hg_bottleneck() and hg_landscape() treat it as essential.
#
# Every row of the Betti curve is read from these intervals: at threshold t
# a class is alive when born at a count >= t and not yet killed (essential,
# or killed at a count < t). The last row is therefore the Z/2 homology of
# the complex truncated at max_dim, the complex the intervals describe.
.ph_window <- function(x, max_dim) {
  max_dim <- .ho_check_count(max_dim, "max_dim", min = 0)
  counts <- x$count
  top <- max(counts)
  asc <- x
  class(asc) <- "simplicial_complex"
  asc$type <- "vr"
  asc$max_scale <- NULL
  asc$filtration <- top - counts
  ph <- Nestimate::persistent_homology(asc, max_dim = max_dim)
  pers <- ph$persistence
  essential <- is.infinite(pers$death)
  pers$birth <- top - pers$birth
  pers$death <- ifelse(essential, 0, top - pers$death)
  pers$persistence <- pers$birth - pers$death
  ord <- .ho_order(-pers$persistence)
  pers <- pers[ord, , drop = FALSE]
  essential <- essential[ord]
  rownames(pers) <- NULL
  thresholds <- .ho_sort(unique(counts), decreasing = TRUE)
  curve <- expand.grid(threshold = thresholds, dimension = 0:max_dim)
  curve$betti <- vapply(seq_len(nrow(curve)), \(i) {
    t <- curve$threshold[i]
    sum(pers$dimension == curve$dimension[i] & pers$birth >= t &
          (essential | pers$death < t))
  }, integer(1L))
  structure(list(betti_curve = curve, persistence = pers,
                 thresholds = thresholds, mode = "clique"),
            class = "persistent_homology")
}

# Private copy of Nestimate's internal complex constructor
# (.make_simplicial_complex, deparse-identical; asserted in
# local_testing_and_equivalence/test-identity-nestimate-simplicial.R), so
# window complexes are the same object Nestimate builds.
.sc_make_complex <- function (simplices, nodes, type) 
{
    seen <- new.env(hash = TRUE, parent = emptyenv())
    for (s in simplices) seen[[paste(.ho_sort(s), collapse = ",")]] <- TRUE
    for (i in seq_along(nodes)) {
        if (is.null(seen[[as.character(i)]])) {
            simplices[[length(simplices) + 1L]] <- i
        }
    }
    dims <- vapply(simplices, function(s) length(s) - 1L, integer(1))
    max_d <- if (length(dims) > 0L) 
        max(dims)
    else 0L
    f_vec <- vapply(0:max_d, function(d) sum(dims == d), integer(1))
    names(f_vec) <- paste0("dim_", 0:max_d)
    n_simplices <- length(simplices)
    n_nodes <- length(nodes)
    max_possible <- sum(vapply(0:max_d, function(d) {
        choose(n_nodes, d + 1L)
    }, numeric(1)))
    density <- if (max_possible > 0) 
        n_simplices/max_possible
    else 0
    mean_dim <- if (n_simplices > 0L) 
        mean(dims)
    else 0
    structure(list(simplices = simplices, nodes = nodes, n_nodes = n_nodes, 
        n_simplices = n_simplices, dimension = max_d, f_vector = f_vec, 
        density = density, mean_dim = mean_dim, type = type), 
        class = "simplicial_complex")
}



# A square logical matrix is an adjacency matrix, read as 0/1 weights; left
# logical it would be taken for sequences of the states "TRUE" and "FALSE".
.sc_logical_network <- function(x) {
  if (is.matrix(x) && is.logical(x) && nrow(x) == ncol(x)) {
    storage.mode(x) <- "numeric"
  }
  x
}

# The weight matrix of a network input (a matrix, or an object carrying one
# in `$weights`: netobject, tna, cograph_network, net_hon).
# Sequences (a long or wide data frame, a list of sequences, or long-format
# arguments) rather than a network: a numeric matrix or a network object
# is a network.
.sc_is_sequence_input <- function(x, action) {
  if (!is.null(action)) return(TRUE)
  if (inherits(x, c("netobject", "netobject_group", "tna", "cograph_network",
                    "net_hon", "net_hypa", "net_mogen"))) {
    return(FALSE)
  }
  if (is.matrix(x)) return(!is.numeric(x))
  is.data.frame(x) || is.list(x)
}

# Distances for a Vietoris-Rips complex: a square numeric matrix is taken
# as distances; a dist object, a non-square numeric matrix or table (rows are
# points), or a data frame of numeric coordinates becomes Euclidean
# distances between its rows.
.sc_distances <- function(x) {
  if (inherits(x, "simplicial_complex")) return(x)
  if (inherits(x, "dist")) return(as.matrix(x))
  if (is.data.frame(x)) {
    numeric_cols <- vapply(x, is.numeric, logical(1L))
    label_cols <- names(x)[vapply(x, \(v) is.character(v) || is.factor(v),
                                  logical(1L))]
    if (!any(numeric_cols) || length(label_cols) > 1L) {
      .thg_bad_input(paste0("points for type = \"vr\" need numeric ",
                            "coordinate columns and at most one label column"))
    }
    points <- as.matrix(x[numeric_cols])
    .sc_check_points(points)
    rownames(points) <- if (length(label_cols)) {
      as.character(x[[label_cols]])
    } else {
      rownames(x)
    }
    return(as.matrix(stats::dist(points)))
  }
  if (is.matrix(x) && is.numeric(x) && nrow(x) != ncol(x)) {
    points <- unclass(x)
    .sc_check_points(points)
    return(as.matrix(stats::dist(matrix(points, nrow(points),
                                        dimnames = dimnames(points)))))
  }
  x
}

# dist() imputes a missing coordinate from the others; a point needs all
# of its coordinates.
.sc_check_points <- function(points) {
  if (anyNA(points)) {
    .thg_bad_input(sprintf(paste0(
      "%d point(s) have a missing coordinate; a Vietoris-Rips complex needs ",
      "every coordinate"), sum(rowSums(is.na(points)) > 0L)))
  }
  invisible(NULL)
}

.sc_weight_matrix <- function(x) {
  w <- if (is.matrix(x)) x else if (is.list(x)) x$weights
  if (!is.matrix(w) || !is.numeric(w) || nrow(w) != ncol(w)) {
    .thg_bad_input(paste0("`direction = \"both\"` needs a square weighted ",
                          "matrix or a network object carrying one"))
  }
  w
}

# `sc` must be a simplicial complex; anything else is refused with
# hypergraphs_bad_input before the estimator sees it.
.sc_check_complex <- function(sc) {
  if (!inherits(sc, "simplicial_complex")) {
    .ho_bad_input("`sc` must be a simplicial_complex from simplicial()")
  }
  invisible(NULL)
}

# One value out of `choices`, as match.arg() reads it (the untouched choice
# vector or NULL gives the first; partial matching), but an unknown value
# raises hypergraphs_bad_input naming the choices.
.sc_choice <- function(value, choices, arg) {
  if (is.null(value) || identical(value, choices)) return(choices[[1L]])
  hit <- if (is.character(value) && length(value) == 1L && !is.na(value)) {
    pmatch(value, choices)
  } else {
    NA_integer_
  }
  if (is.na(hit)) {
    .thg_bad_input(sprintf("`%s` must be one of %s; got %s", arg,
                           paste(sprintf("\"%s\"", choices), collapse = ", "),
                           deparse1(value)))
  }
  choices[[hit]]
}

# A single TRUE or FALSE.
.sc_flag <- function(value, arg) {
  if (!(is.logical(value) && length(value) == 1L && !is.na(value))) {
    .thg_bad_input(sprintf("`%s` must be TRUE or FALSE", arg))
  }
  invisible(value)
}

# The arguments of simplicial() each type reads, besides `x` and `type`.
# Long-format arguments describe sequences, which a clique complex also
# takes (it is then built on their transition network).
.sc_long_args <- c("action", "actor", "time", "session", "time_threshold",
                   "timezone")
.sc_type_args <- list(
  clique = c("threshold", "direction", "max_dim", "verify", .sc_long_args),
  window = c("window", "min_count", "validate", "alpha", "null", "n_null",
             "seed", "max_dim", .sc_long_args),
  pathway = c("max_dim", "max_pathways", "anomaly", "..."),
  vr = c("max_dim", "max_scale"),
  rips = c("max_dim", "max_scale"),
  hypergraph = c("min_count", "max_dim", "verify")
)

# Refuse every argument given to simplicial() that the chosen type does not
# read: the validation controls only with `validate = TRUE`, and the shuffle
# controls only under the swap null. `given` are the names of the matched
# call, `...` standing for any extra argument.
.sc_refuse_args <- function(given, type, validate, null) {
  given <- setdiff(given, c("x", "type", ""))
  allowed <- .sc_type_args[[type]]
  if (identical(type, "window")) {
    if (!isTRUE(validate)) {
      allowed <- setdiff(allowed, c("alpha", "null", "n_null", "seed"))
    } else if (identical(.sc_choice(null, c("swap", "hypergeometric"), "null"),
                         "hypergeometric")) {
      allowed <- setdiff(allowed, c("n_null", "seed"))
    }
  }
  extra <- setdiff(given, allowed)
  if (length(extra) == 0L) return(invisible(NULL))
  extra[extra == "..."] <- "an extra argument"
  hint <- if (identical(type, "window") && !isTRUE(validate) &&
              any(extra %in% c("alpha", "null", "n_null", "seed"))) {
    " (the validation controls need `validate = TRUE`)"
  } else {
    ""
  }
  .thg_bad_input(sprintf("%s: not read by simplicial(type = \"%s\")%s",
                         paste(ifelse(extra == "an extra argument", extra,
                                      sprintf("`%s`", extra)),
                               collapse = ", "),
                         type, hint))
}

# A weight or distance matrix with a missing value describes no complex:
# refused before construction rather than left to fail inside the clique
# enumeration or to enter a filtration.
.sc_check_complete <- function(x) {
  w <- if (is.matrix(x)) x else if (is.list(x) && !is.data.frame(x)) x$weights
  if (is.matrix(w) && is.numeric(w) && anyNA(w)) {
    n_missing <- sum(is.na(w))
    .thg_bad_input(sprintf(paste0(
      "the weight or distance matrix has %d missing value%s; a complex ",
      "needs every entry"), n_missing, if (n_missing == 1L) "" else "s"))
  }
  invisible(NULL)
}
