# ---------------------------------------------------------------------------
# Shared accessor plumbing
#
# Every hypergraphs accessor that can return many rows takes `top =`. It is
# applied LAST -- after `what`, after every filter (`order_min`, `min_count`,
# `dim`, `k`, `dimension`, `significant`, ...) and after `sort_by` -- so
# `sort_by` and `top` compose: `top = n` means "the first n rows of the table
# as it would otherwise have been returned". Semantics match
# the path counters' `top =`, which shipped first.
#
# This exists so that a caller never has to write head() on the public
# surface. A vignette line that subsets, sorts or filters a returned table is
# a defect; the accessor owns the argument instead.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# One vocabulary for column names
#
# Every table hg_get() returns names the same quantity the same way:
# `count` (observations of the row's unit), `expected`, `z`, `p_value`,
# `p_adj`, `significant` (a test), `ci_lower` / `ci_upper`,
# `log_likelihood`, `df`, `aic`, `bic`, `community`, `run`, `dimension`,
# `node` (one node), `members` (a set of nodes, comma separated), `path`
# (an ordered sequence of states). Tables that come from an imported
# estimator are renamed on the way out with .ho_rename().
# ---------------------------------------------------------------------------

#' Rename columns of a data frame by a map of old to new names
#'
#' @param d A data.frame.
#' @param map Named character vector, `c(old = "new")`; names absent from
#'   `d` are ignored.
#' @return `d` with the mapped columns renamed.
#' @noRd
.ho_rename <- function(d, map) {
  hit <- names(d) %in% names(map)
  names(d)[hit] <- map[names(d)[hit]]
  d
}

#' Print the first rows of a result's default table
#'
#' Every print method ends here: the header lines are the method's own, the
#' rows are those of `hg_get(x)`.
#'
#' @param x A result object with an `hg_get()` method.
#' @param n Number of rows to show.
#' @param ... Passed to `hg_get()`.
#' @param zap Names of columns shown to six digits of their largest value.
#'   The shares of a fitted mixture reach 1e-100, which would print the
#'   whole column in scientific notation; the table of `hg_get()` keeps
#'   the fitted values.
#' @return `NULL`, invisibly.
#' @noRd
.ho_print_table <- function(x, n = 10L, ..., zap = NULL) {
  n <- .ho_check_count(n, "n", allow_inf = TRUE)
  table <- hg_get(x, ...)
  if (nrow(table) == 0L) {
    .ho_cat("(no rows)\n")
    return(invisible(NULL))
  }
  shown <- if (is.finite(n)) utils::head(table, n) else table
  zap <- intersect(zap, names(shown))
  shown[zap] <- lapply(shown[zap], zapsmall, digits = 6L)
  print(shown, row.names = FALSE)
  rest <- nrow(table) - nrow(shown)
  if (rest > 0L) {
    .ho_cat(sprintf("... %d more row%s\n", rest, if (rest == 1L) "" else "s"))
  }
  invisible(NULL)
}

#' Match a `what` argument, refusing an unknown value with a classed error
#'
#' `match.arg()` for the `what` argument of every accessor and verb: the same
#' defaults (`NULL` or the untouched choice vector give the first choice) and
#' partial matching, but an unknown value raises `hypergraphs_bad_input`
#' naming the tables the object holds. Without `choices` they are read from
#' the caller's `what` formal, as `match.arg()` does.
#'
#' @param what The value passed by the user.
#' @param choices Character vector of allowed values.
#' @return One element of `choices`.
#' @noRd
.ho_match_what <- function(what, choices) {
  if (missing(choices)) {
    caller <- sys.parent()
    choices <- eval(formals(sys.function(caller))[["what"]],
                    envir = sys.frame(caller))
  }
  if (is.null(what) || identical(what, choices)) return(choices[[1L]])
  hit <- if (is.character(what) && length(what) == 1L && !is.na(what)) {
    pmatch(what, choices)
  } else {
    NA_integer_
  }
  if (is.na(hit)) {
    .thg_bad_input(sprintf("`what` must be one of %s; got %s",
                           paste(sprintf("\"%s\"", choices), collapse = ", "),
                           deparse1(what)))
  }
  choices[[hit]]
}

#' Truncate a tidy accessor result to its first `top` rows
#'
#' @param x A data.frame, already filtered and ordered.
#' @param top Integer or NULL. NULL returns `x` unchanged.
#' @return `x`, or its first `top` rows with row names reset.
#' @noRd
.ho_top <- function(x, top) {
  if (is.null(top)) return(x)
  top <- .ho_check_count(top, "top")
  out <- utils::head(x, top)
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------
# hg_get(): the one reader
#
# Every hypergraphs object -- a hypergraph, a memory network, a simplicial
# complex, an inference or community result -- is read through hg_get().
# Each class registers an hg_get.<class> method; `what =` picks a secondary
# table and every filter, ordering and `top` is a named argument of that
# method. hypergraphs registers no as.data.frame() method.
# ---------------------------------------------------------------------------

#' Extract tables from hypergraphs objects
#'
#' Extract tables from objects returned by the hypergraphs package, including
#' hypergraphs, memory networks, simplicial complexes, inference results and
#' community detection results.
#'
#' Use `what` to select a table. By default, `hg_get()` returns the primary
#' table of the object. Available filters and sorting options depend on the
#' class of `x` and the selected table.
#'
#' @section Tables by class:
#' Where multiple tables are available, the first is returned by default.
#' \describe{
#'   \item{`net_hg` (hypergraphs)}{`"edges"`, `"nodes"`, `"memberships"`,
#'     `"sets"`, `"state_counts"`, `"edge_data"`; see [hg_get.net_hg()].}
#'   \item{`text_hypergraph`}{`"weights"`, `"documents"`, `"vocabulary"`,
#'     `"sentences"`; see [hg_get.text_hypergraph()].}
#'   \item{`net_hg_backbone` ([hg_backbone()])}{The tables of the hypergraph
#'     it is, and `"roles"` and `"summary"`.}
#'   \item{`net_temporal_hypergraph`}{`"memberships"`, `"edges"`,
#'     `"nodes"`.}
#'   \item{`net_hg_snapshots` ([hg_snapshots()])}{A table containing one row
#'     of size statistics per snapshot. Leave `what = NULL`.}
#'   \item{`net_hg_pairwise` ([pairwise_network()])}{`"edges"`, `"nodes"`.}
#'   \item{`net_hg_topics` ([hg_topics()])}{`"topics"`, `"shares"`,
#'     `"words"`, `"documents"`, `"restarts"`, `"prevalence"`.}
#'   \item{`net_hg_mmsbm` ([hg_mmsbm()])}{`"membership"`, `"nodes"`,
#'     `"affinity"`, `"restarts"`.}
#'   \item{`hg_classification` ([hg_classify()] with `holdout`)}{
#'     `"predictions"`, `"accuracy"`, `"classes"`, `"confusion"`.}
#'   \item{`hg_communities` ([hg_communities()] applied to a hypergraph)}{
#'     `"medoid"`, `"partitions"`, `"runs"`, `"sizes"`, `"ami"`, `"ari"`,
#'     `"nmi"`, `"weights"`; see [hg_get.hg_communities()].}
#'   \item{`hypergraphs_community_comparison` ([hg_compare_communities()])}{
#'     `"summary"`, `"similarity"`, `"sizes"`, `"quality"`.}
#'   \item{`hypergraphs_motifs` ([hg_motifs()])}{`"test"`, `"draws"`.}
#'   \item{`net_hon` ([hon()])}{`"rules"`, `"nodes"`, `"pathways"`.}
#'   \item{`net_honem` ([honem()])}{`"embeddings"`, `"variance"`.}
#'   \item{`net_hypa` ([hypa()] applied to sequences)}{`"anomalies"`,
#'     `"scores"`, `"over"`, `"under"`, `"pathways"`.}
#'   \item{`net_mogen` ([mogen()])}{`"orders"`, `"transitions"`, `"paths"`,
#'     `"pathways"`.}
#'   \item{`net_markov_order` and `net_markov_order_group`
#'     ([markov_order()])}{`"orders"`, `"null"`.}
#'   \item{`net_path_dependence` ([memory()])}{`"contexts"`.}
#'   \item{`net_markov_stability` and `net_markov_stability_group`
#'     ([hg_markov_stability()])}{`"states"`, `"passage_time"`,
#'     `"stationary"`.}
#'   \item{`hypergraphs_bootstrap` ([hg_bootstrap()])}{`"edges"`.}
#'   \item{`hypergraphs_hg_comparison` ([hg_compare()] applied to a
#'     hypergraph)}{`"nodes"`, with one row per node and measure.}
#'   \item{`hypergraphs_memory_group` and `hypergraphs_bootstrap_group`}{
#'     Tables from [hon()] and [hg_bootstrap()], respectively, combined
#'     across groups.}
#'   \item{`hypergraphs_comparison` ([hg_compare()])}{`"edges"`,
#'     `"global"`.}
#'   \item{`hypergraphs_memory_communities` ([hg_communities()] applied to
#'     a memory network)}{`"states"`, `"physical"`, `"modules"`, `"trials"`,
#'     `"first_order"`, `"codelength"`.}
#'   \item{`hypergraphs_summary` (`summary()` of a result)}{One table for
#'     each part of the summary, using the names shown in the printed
#'     summary.}
#'   \item{`simplicial_complex` ([simplicial()])}{`"simplices"`,
#'     `"f_vector"`, `"betti"`, `"degree"`, `"validation"`.}
#'   \item{`q_analysis` ([hg_qanalysis()])}{`"q_levels"`, `"nodes"`.}
#'   \item{`persistent_homology` ([hg_homology()])}{`"persistence"`,
#'     `"betti"`.}
#'   \item{`persistence_landscape` ([hg_landscape()])}{`"landscape"`.}
#' }
#'
#' @param x An object returned by the hypergraphs package.
#' @param what Name of the table to return. The default, `NULL`, selects
#'   the primary table of `x`. See *Tables by class* for the available
#'   tables. For a pairwise network, use `"edges"` (default) or `"nodes"`.
#' @param sort_by Name of a supported column by which to sort the selected
#'   table. For hypergraphs, use `"size"` or `"weight"` for edges,
#'   `"degree"` for nodes, or `"weight"` for memberships. For pairwise
#'   networks, use `"weight"` for edges or `"degree"` or `"strength"` for
#'   nodes. These options sort rows in decreasing order. The default,
#'   `NULL`, preserves the original row order.
#' @param top Positive integer specifying the maximum number of rows to
#'   return after filtering and sorting. The default, `NULL`, returns all
#'   rows. For grouped [hon()] and [hg_bootstrap()] results, the limit
#'   applies separately to each group. This argument is not supported for
#'   snapshots, motif tests, memory communities or comparisons of community
#'   fits.
#' @param ... Additional named arguments for filtering and sorting the
#'   selected table. Omit optional filters to retain all rows. See
#'   *Tables by class* for the available tables.
#'
#'   **Text and classification**
#'   \describe{
#'     \item{`node`}{Document IDs, or a table containing a `node` column,
#'       used to filter `"documents"` or classification `"predictions"`.}
#'     \item{`split`}{Select predictions for `"train"`, `"test"` or
#'       `"unlabeled"` documents.}
#'     \item{`correct`}{Select correct (`TRUE`) or incorrect (`FALSE`)
#'       test predictions.}
#'     \item{`sort_by`}{Sort predictions by `"score"` or `"margin"`, or
#'       vocabulary by `"count"` or `"doc_freq"`, in decreasing order.}
#'   }
#'
#'   **Topic models from [hg_topics()]**
#'   \describe{
#'     \item{`n`}{Number of words to return per topic in the `"words"`
#'       table. The default is `10`.}
#'     \item{`topic`}{Topic labels, such as `"Topic 3"`, used to filter
#'       `"shares"`, `"words"` or `"prevalence"`.}
#'     \item{`group`}{Document groups used to calculate `"prevalence"`.
#'       Specify groups as the name of a document column, a vector named
#'       by document ID, or a table containing `node` and one of `label`,
#'       `cluster`, `community` or `predicted`.}
#'   }
#'
#'   **Community fits from [hg_communities()]**
#'   \describe{
#'     \item{`converged`}{Filter the IRMM `"runs"` table to retain runs
#'       that converged (`TRUE`) or reached the iteration limit (`FALSE`).}
#'     \item{`sort_by`}{Sort `"runs"` by `"n_communities"` or, for IRMM
#'       results, by `"modularity"` or `"iterations"`.}
#'     \item{`community`}{Integer community IDs used to filter the
#'       `"states"`, `"physical"` or `"modules"` tables of memory
#'       community results.}
#'     \item{`overlapping`}{For `"physical"`, use `TRUE` to retain only
#'       states belonging to more than one community. The default is
#'       `FALSE`.}
#'   }
#'
#'   **Rules, bootstrap samples and comparisons**
#'   \describe{
#'     \item{`order_min`}{Minimum context order for [hon()] rules or
#'       [hg_bootstrap()] edges. Use `2` to exclude first-order rules.}
#'     \item{`min_support`}{Minimum bootstrap support, between 0 and 1.}
#'     \item{`measure`}{One or more computed centrality measures to retain
#'       in a hypergraph comparison.}
#'     \item{`significant`}{Use `TRUE` to retain only rows with adjusted
#'       p-values below the significance threshold in the node or edge
#'       tables returned by [hg_compare()]. The default is `FALSE`.}
#'     \item{`sort_by`}{Sort rules or bootstrap edges by `"count"` or
#'       `"probability"`, or bootstrap edges by `"support"`. For
#'       comparisons, use `"p_adj"` (increasing order), `"abs_diff"`
#'       (decreasing order) or `"count"` (rule edges only).}
#'   }
#'
#'   **Paths and transitions**
#'   \describe{
#'     \item{`order`}{Context order for [hon()] pathways, or model layer
#'       for [mogen()] transitions or pathways. The default includes all
#'       context orders for [hon()] and selects the fitted order for
#'       [mogen()].}
#'     \item{`k`}{Path length, measured in states, for the [mogen()]
#'       `"paths"` table. Must be between 2 and the highest model order
#'       plus 1. The default is `2`.}
#'     \item{`min_count`}{Minimum count for [hon()] pathways, [mogen()]
#'       transitions or pathways, or [memory()] contexts. The default is
#'       `1` for pathways and transitions; no count filter is applied by
#'       default to memory contexts.}
#'     \item{`min_prob`}{Minimum probability for [hon()] or [mogen()]
#'       pathways. The default is `0`.}
#'     \item{`flips`}{For [memory()] results, select contexts in which the
#'       most likely next state differs from (`TRUE`) or agrees with
#'       (`FALSE`) the first-order prediction. The default sorting option
#'       is `sort_by = "kl"`.}
#'     \item{`type`}{Select [hypa()] anomalies or pathways using `"all"`,
#'       `"over"` or `"under"`. The default is inherited from the fitted
#'       object.}
#'     \item{`order_by`}{Sort HYPA tables other than `"pathways"` by
#'       `"sig"`, `"ratio"`, `"freq"` or `"path"`. The default is
#'       inherited from the fitted object. See [hg_get.net_hypa()].}
#'   }
#'
#'   **Markov stability from [hg_markov_stability()]**
#'   \describe{
#'     \item{`from`}{Starting states to retain in `"passage_time"`.
#'       By default, all starting states are included.}
#'     \item{`to`}{Destination states to retain in `"passage_time"`.
#'       By default, all destination states are included.}
#'     \item{`decreasing`}{Logical. When `sort_by` specifies a column,
#'       sort in decreasing (`TRUE`, the default) or increasing
#'       (`FALSE`) order.}
#'   }
#'
#'   **Simplicial complexes and persistence**
#'   \describe{
#'     \item{`dimension`}{Dimension to retain when extracting simplices,
#'       validation sets or persistent homology. Dimension 0 corresponds
#'       to vertices in a simplicial complex or connected components in
#'       homology.}
#'     \item{`normalized`}{Logical. For the simplicial `"degree"` table,
#'       divide each count by its maximum possible value (`TRUE`) or
#'       return the original counts (`FALSE`, the default).}
#'     \item{`sort_by`}{Use `"persistence"` to sort the persistence table
#'       from the longest-lived to the shortest-lived features.}
#'     \item{`k`}{Positive integer specifying the level of a persistence
#'       landscape to return. By default, all levels are returned.}
#'   }
#' @return A base `data.frame` with one row per observation in the selected
#'   table. If no method is available for the class of `x`, an error of
#'   class `hypergraphs_bad_input` is raised, identifying the unsupported
#'   class.
#' @examples
#' hg <- hypergraph_window(list(s1 = c("a", "b", "a", "c")), window = 2L)
#' hg_get(hg)
#' hg_get(hg, what = "nodes", sort_by = "degree", top = 2)
#'
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' net <- hon(seqs, max_order = 2)
#' hg_get(net, what = "rules", sort_by = "count", top = 2)
#' hg_get(net, what = "pathways", min_count = 1, min_prob = 0.1)
#' hg_get(mogen(seqs, max_order = 2), what = "paths", k = 2)
#'
#' # two groups of sequences: random steps against a fixed cycle
#' set.seed(1)
#' random <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
#'                     simplify = FALSE)
#' cycle <- replicate(6, rep(c("a", "b", "c", "b"), 3), simplify = FALSE)
#' groups <- hon(c(random, cycle), group = rep(c("random", "cycle"), each = 6),
#'               max_order = 2)
#' test <- hg_compare(groups, n_perm = 99, seed = 1)
#' hg_get(test, significant = TRUE, sort_by = "p_adj", top = 3)
#' @export
hg_get <- function(x, what = NULL, ...) {
  UseMethod("hg_get")
}

#' @rdname hg_get
#' @export
hg_get.default <- function(x, what = NULL, ...) {
  stop(errorCondition(
    sprintf(paste0("hg_get() has no table for an object of class %s. ",
                   "It reads the objects hypergraphs' constructors and verbs ",
                   "return."),
            paste(sprintf("`%s`", class(x)), collapse = "/")),
    class = "hypergraphs_bad_input", call = NULL))
}

#' Drop a result table's subclasses, keeping a plain data.frame
#'
#' Several verbs return a data.frame with a subclass (for its print or plot
#' method). Internally, when the plain table is needed, the subclasses in
#' front of `"data.frame"` are dropped -- what base `hg_get()` does
#' for a data.frame, spelled out so no package object is ever read through
#' `hg_get()`.
#'
#' @param x A data.frame, possibly subclassed.
#' @return `x` with class `"data.frame"`.
#' @noRd
.ho_plain <- function(x) {
  cl <- oldClass(x)
  i <- match("data.frame", cl)
  if (!is.na(i) && i > 1L) class(x) <- cl[-seq_len(i - 1L)]
  x
}

# ---------------------------------------------------------------------------
# Results of the imported estimators
#
# hon(), honem(), mogen(), markov_order(), memory(), hg_markov_stability(),
# hg_homology(), hg_landscape() and hg_qanalysis() return the estimator's
# object with one class in front, `hypergraphs_result`, so that it prints as
# every hypergraphs result does: a header line and its default table. Every
# other method (summary, plot, the estimator's own verbs) is the
# estimator's, reached through the next class.
# ---------------------------------------------------------------------------

#' Mark an estimator's result as a hypergraphs result
#' @param x The estimator's object.
#' @return `x` with class `hypergraphs_result` in front.
#' @noRd
.ho_result <- function(x) {
  if (inherits(x, "hypergraphs_result")) return(x)
  structure(x, class = c("hypergraphs_result", class(x)))
}

#' The estimator's object without the hypergraphs class
#' @noRd
.ho_unresult <- function(x) {
  class(x) <- setdiff(class(x), "hypergraphs_result")
  x
}

#' One line naming a result and its main settings
#' @noRd
.ho_result_header <- function(x) {
  cls <- setdiff(class(x), "hypergraphs_result")[1L]
  switch(cls,
    net_hon = sprintf(paste0(
      "Higher-order network: %s, %s, %s ",
      "(highest order %d, min_freq %d, %s)"),
      .ho_n(length(x$first_order_states), "state"), .ho_n(x$n_nodes, "node"),
      .ho_n(nrow(x$ho_edges), "rule"),
      x$max_order_observed, x$min_freq, .ho_n(x$n_trajectories, "sequence")),
    net_honem = sprintf("Higher-order network embedding: %s in %s",
                        .ho_n(x$n_nodes, "node"), .ho_n(x$dim, "dimension")),
    net_mogen = sprintf(paste0(
      "Multi-order generative model: order %d selected by %s ",
      "(orders %d to %d, %s)"),
      x$optimal_order, toupper(x$criterion), min(x$orders), max(x$orders),
      .ho_n(x$n_paths, "path")),
    net_markov_order = sprintf(paste0(
      "Markov order test: order %d selected (%s, %s)"),
      x$optimal_order, .ho_n(x$n_sequences, "sequence"),
      .ho_n(x$n_perm, "permutation")),
    net_markov_order_group = sprintf("Markov order tests by group: %d groups",
                                     length(x)),
    net_path_dependence = sprintf(paste0(
      "Memory of order %d: %s, %d of them %s the most likely next state"),
      x$order, .ho_n(nrow(x$contexts), "context"), sum(x$contexts$flips),
      if (sum(x$contexts$flips) == 1) "changes" else "change"),
    net_markov_stability = sprintf("Markov stability of %s",
                                   .ho_n(nrow(x$stability), "state")),
    net_markov_stability_group = sprintf("Markov stability by group: %d groups",
                                         length(x)),
    persistent_homology = sprintf(
      "Persistent homology: %d features in dimension%s %s",
      nrow(x$persistence),
      if (length(unique(x$persistence$dimension)) == 1L) "" else "s",
      paste(.ho_sort(unique(x$persistence$dimension)), collapse = ", ")),
    persistence_landscape = sprintf(
      "Persistence landscape of dimension %d: %d landscape%s on %d points",
      x$dimension, x$k_max, if (x$k_max == 1L) "" else "s",
      length(x$t_grid)),
    q_analysis = sprintf("Q-analysis: highest q = %d", x$max_q),
    sprintf("A %s result", cls)
  )
}

#' @rdname print.hypergraphs_result
#' @export
hg_get.hypergraphs_result <- function(x, ...) NextMethod()

#' Print an estimator result
#'
#' Prints a one-line description of the result and its main settings,
#' followed by the first rows of the default table returned by [hg_get()].
#'
#' @param x A result returned by [hon()], [honem()], [mogen()],
#'   [markov_order()], [memory()], [hg_markov_stability()], [hg_homology()],
#'   [hg_landscape()] or [hg_qanalysis()].
#' @param n Number of table rows to print. Defaults to `10`.
#' @param ... Ignored by `print()`. To extract data with [hg_get()], use
#'   the table selection and filtering arguments of the underlying fit.
#'   The following arguments are available for `plot()`:
#'
#'   \describe{
#'     \item{`combined`}{For persistence diagrams, q-analysis and Markov
#'       order plots with both panels, `TRUE` (default) combines the panels
#'       into a single plot. Use `FALSE` to return a list of separate plots.}
#'     \item{`panel`}{For [markov_order()], select both panels (`"both"`,
#'       the default), the information criteria (`"ic"`) or the permutation
#'       results (`"permutation"`).}
#'     \item{`dims`}{For [honem()], two embedding dimensions to plot.
#'       Defaults to `c(1, 2)`.}
#'     \item{`top`}{For [memory()], the maximum number of contexts to
#'       display. Defaults to `15`.}
#'     \item{`title`}{Optional title for a [memory()] plot or a
#'       passage-time heatmap.}
#'     \item{`value_size`}{Text size of the values displayed in a
#'       passage-time heatmap. Defaults to `2.5`. Other styling arguments
#'       are described in [cograph::plot_heatmap()]. The method sets the
#'       colors, value precision, axis titles and legend title.}
#'   }
#'
#'   Higher-order network plots, Markov state panels, barcodes and
#'   persistence landscapes do not accept additional arguments.
#' @return `print()` returns `x` invisibly.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' print(hon(seqs, max_order = 2), n = 3)
#' @export
print.hypergraphs_result <- function(x, n = 10L, ...) {
  .ho_cat(.ho_result_header(x), "\n", sep = "")
  .ho_print_table(x, n)
  invisible(x)
}

# ---------------------------------------------------------------------------
# summary(): every table of a result as a list of data frames
#
# summary(x) returns a `hypergraphs_summary`, a list whose elements are the
# data frames hg_get(x, what = ) returns, named after `what`, plus the
# overall figures of a result as further named data frames. The result
# itself is left untouched, so every field the estimator's own methods read
# keeps its shape; the summary is where `$` gives a clear table.
# ---------------------------------------------------------------------------

#' The `what` values of the hg_get() method that reads `x`
#' @noRd
.ho_what_values <- function(x) {
  probe <- if (inherits(x, c("hypergraphs_memory_group", "hypergraphs_bootstrap_group",
                             "net_markov_order_group")) && length(x)) {
    x[[1L]]
  } else {
    x
  }
  for (cls in class(probe)) {
    method <- utils::getS3method("hg_get", cls, optional = TRUE)
    if (!is.null(method) && "what" %in% names(formals(method))) {
      what <- formals(method)$what
      return(unique(if (is.call(what)) eval(what) else what))
    }
  }
  NULL
}

#' Build a hypergraphs summary from a result's tables
#'
#' @param x A result with an hg_get() method.
#' @param extra Named list of further data frames (overall figures).
#' @return A `hypergraphs_summary`.
#' @noRd
.ho_summary <- function(x, extra = list()) {
  whats <- .ho_what_values(x)
  tables <- if (is.null(whats)) {
    list(table = hg_get(x))
  } else {
    # a table the object does not hold (e.g. sentences of a bag-of-words
    # corpus) is refused with hypergraphs_bad_input and left out
    stats::setNames(lapply(whats, \(w) {
      tryCatch(hg_get(x, what = w),
               hypergraphs_bad_input = function(e) NULL)
    }), whats)
  }
  tables <- c(Filter(Negate(is.null), tables), extra)
  structure(tables, class = "hypergraphs_summary",
            header = .ho_summary_header(x))
}

#' The first line a result prints, for the header of its summary
#'
#' Printed with `n = 1` when the print method takes `n`, so no table is
#' formatted only to be thrown away. A method without `n` passes it on to
#' `print.default()`, where it partially matches `na.print` and fails; that
#' object is printed as it is. The line is captured at the widest console
#' R allows, so a header that a narrow console breaks is kept whole; the
#' summary breaks it again when it is printed.
#'
#' @param x A result.
#' @return One string.
#' @noRd
.ho_summary_header <- function(x) {
  method <- Find(Negate(is.null), lapply(class(x), \(cls) {
    utils::getS3method("print", cls, optional = TRUE)
  }))
  takes_n <- !is.null(method) && "n" %in% names(formals(method))
  # the header is read as one line: the console is set to its widest for
  # what base R prints, and .ho_cat() is told to break no line at all, so
  # that a header beyond those 10,000 columns is kept whole too
  old <- options(width = 10000L)
  .ho_state$header <- NULL
  .ho_state$whole_lines <- TRUE
  on.exit({
    options(old)
    .ho_state$whole_lines <- FALSE
    .ho_state$header <- NULL
  }, add = TRUE)
  shown <- utils::capture.output(if (takes_n) print(x, n = 1L) else print(x))
  # A print method writes its header with its first .ho_cat() call. A line
  # break inside that call comes from a label, and would end the header at
  # the break: it is shown as a space.
  written <- .ho_state$header
  if (is.null(written) || !startsWith(written, shown[1L])) return(shown[1L])
  gsub("[[:space:]]*[\r\n]+[[:space:]]*", " ", sub("\n$", "", written))
}

#' @rdname result-summary
#' @param x A `hypergraphs_summary`.
#' @param what For [hg_get()] on a summary: the name of one of its tables.
#'   Default: the first.
#' @param top For [hg_get()] on a summary: the first `top` rows of the
#'   table. `NULL` (default) returns every row.
#' @export
hg_get.hypergraphs_summary <- function(x, what = names(x)[1L], ...,
                                       top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_summary`")
  what <- .ho_match_what(what, names(x))
  .ho_top(x[[what]], top)
}

#' @param n For `print()`: number of rows of each table to show. Default
#'   `5`.
#' @param ... Ignored by `print()` and `summary()`. Leave empty for [hg_get()].
#' @rdname result-summary
#' @export
print.hypergraphs_summary <- function(x, n = 5L, ...) {
  .ho_cat(attr(x, "header"), "\n", sep = "")
  .ho_cat(sprintf("Tables: %s\n", paste(names(x), collapse = ", ")))
  lapply(names(x), \(name) {
    table <- x[[name]]
    .ho_cat(sprintf("\n%s (%d row%s)\n", name, nrow(table),
                    if (nrow(table) == 1L) "" else "s"))
    if (nrow(table) > 0L) {
      print(utils::head(table, as.integer(n)), row.names = FALSE)
    }
  })
  invisible(x)
}

#' Summarize estimator results
#'
#' Collects all available tables from a result into a single summary object.
#' The tables are named using the corresponding `what` values of [hg_get()]
#' and can be retrieved in the same way as from the original result. For
#' example, `hg_get(summary(x), what = "validation")` returns the same
#' data frame as `hg_get(x, what = "validation")`.
#'
#' Overall statistics, where available, are included as additional tables
#' with one row overall or one row per group. Tables that are not available
#' for the supplied result are omitted. The original result is unchanged.
#'
#' @name result-summary
#' @param object A result returned by [hon()], [honem()], [mogen()],
#'   [markov_order()], [memory()], [hg_markov_stability()], [hypa()] applied
#'   to sequences, [hg_bootstrap()], [hg_compare()], [hg_communities()],
#'   [hg_compare_communities()], [hg_mmsbm()], [hg_motifs()], [simplicial()],
#'   [hg_homology()], [hg_landscape()] or [hg_qanalysis()].
#' @return A `hypergraphs_summary` object containing data frames accessible
#'   through [hg_get()]. Its print method displays the first rows of each
#'   table.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
#'              c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
#' fit_summary <- summary(memory(seqs, order = 2, min_count = 1))
#' fit_summary
#' hg_get(fit_summary, what = "contexts")
NULL

#' @rdname result-summary
#' @export
summary.hypergraphs_result <- function(object, ...) {
  extra <- if (inherits(object, "net_path_dependence")) {
    chain <- object$chain
    list(overall = data.frame(
      n_contexts = as.integer(chain$n_contexts),
      n_flips = as.integer(chain$n_flips),
      kl_weighted = as.numeric(chain$KL_weighted),
      entropy_drop_weighted = as.numeric(chain$H_drop_weighted)))
  } else if (inherits(object, "net_markov_order")) {
    list(overall = data.frame(
      optimal_order = as.integer(object$optimal_order),
      aic_order = as.integer(object$aic_order),
      bic_order = as.integer(object$bic_order),
      n_sequences = as.integer(object$n_sequences),
      n_permutations = as.integer(object$n_perm)))
  } else {
    list()
  }
  .ho_summary(object, extra)
}

#' @rdname print.hypergraphs_result
#' @param y Unused.
#' @param what For a Markov stability result, select `"states"` (default)
#'   to display a bar plot for each measure, or `"passage_time"` to display
#'   a heatmap of mean first-passage times, with rows representing starting
#'   states.
#' @param state For a higher-order network returned by [hon()], the states
#'   whose memory nodes are plotted. Use `NULL` (default) to include all
#'   states.
#' @param type For persistent homology, select `"barcode"` (default) or
#'   `"diagram"` to display the Betti curve alongside the persistence
#'   diagram. Additional arguments, such as `combined`, can be supplied
#'   through `...`. For [mogen()], select `"ic"` (default) or `"likelihood"`.
#' @return For persistent homology, `plot()` returns a ggplot barcode by
#'   default. Each bar represents a feature and extends from its birth
#'   to its death along the filtration. Each homological dimension has
#'   a separate panel, with the longest bars at the top. Features that
#'   persist until the end of the filtration are indicated by arrows.
#'   Decreasing filtrations, such as clique or count filtrations starting
#'   at the largest weight or count, are displayed from left to right
#'   on a logarithmic axis when all filtration values are positive.
#'
#'   For a persistence landscape, `plot()` returns a ggplot showing all
#'   landscapes that are not identically zero, distinguished by color
#'   and line type.
#'
#'   For a Markov stability result, `plot()` returns a ggplot.
#'
#'   For a higher-order network returned by [hon()], `plot()` returns a
#'   ggplot heatmap of transition probabilities. Rows represent memory
#'   nodes, grouped by their final state and ordered by memory length.
#'   Columns represent possible next states, and each cell displays the
#'   corresponding transition probability. Differences between rows
#'   within the same state indicate how the preceding path affects the
#'   distribution of the next state.
#'
#'   For all other results, the plot is produced by the corresponding
#'   estimator's plotting method.
#' @export
plot.hypergraphs_result <- function(x, y, what = c("states", "passage_time"),
                                  state = NULL, type = NULL, ...) {
  if (!is.null(type) && !inherits(x, c("persistent_homology", "net_mogen"))) {
    .ho_bad_input(sprintf("`type` is not supported for plot() of a %s result",
                          setdiff(class(x), "hypergraphs_result")[1L]))
  }
  if (!is.null(state) && !inherits(x, "net_hon")) {
    .ho_bad_input(sprintf("`state` is an argument for plot() of a higher-order network, not of a %s result",
                          setdiff(class(x), "hypergraphs_result")[1L]))
  }
  if (inherits(x, "net_hon")) {
    if (!missing(what)) {
      .ho_bad_input("`what` is an argument for plot() of a Markov stability result, not of a higher-order network")
    }
    .ho_no_dots(..., .for = "plot() of a higher-order network")
    return(.hon_plot(x, state))
  }
  if (inherits(x, "net_markov_stability")) {
    what <- .ho_match_what(what)
    # only the heatmap of passage times takes further arguments (cograph's)
    if (identical(what, "states")) {
      .ho_no_dots(..., .for = "plot() of a Markov stability result with `what = \"states\"`")
    }
    return(.hms_plot(x, what, ...))
  }
  if (!missing(what)) {
    .ho_bad_input(sprintf("`what` is an argument for plot() of a Markov stability result, not of a %s result",
                          setdiff(class(x), "hypergraphs_result")[1L]))
  }
  if (inherits(x, "persistent_homology")) {
    type <- .sc_choice(type %||% "barcode", c("barcode", "diagram"), "type")
    if (identical(type, "diagram")) return(NextMethod())
    .ho_no_dots(..., .for = "plot() of persistent homology with `type = \"barcode\"`")
    return(.ph_barcode(x))
  }
  if (!inherits(x, "persistence_landscape")) return(NextMethod())
  .ho_no_dots(..., .for = "plot() of a persistence landscape")
  curves <- hg_get(x)
  drawn <- unique(curves$k[curves$value > 0])
  curves <- curves[curves$k %in% drawn, , drop = FALSE]
  curves$landscape <- factor(curves$k, levels = drawn)
  ggplot2::ggplot(curves, ggplot2::aes(x = .data$t, y = .data$value,
                                       colour = .data$landscape,
                                       linetype = .data$landscape)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_colour_manual(
      values = rep_len(.thg_okabe_ito, length(drawn))) +
    ggplot2::labs(x = "filtration value", y = "landscape value",
                  colour = "landscape", linetype = "landscape",
                  title = sprintf("Persistence landscapes, dimension %d",
                                  x$dimension)) +
    ggplot2::theme_minimal(base_size = 12)
}

# A persistence barcode. A descending filtration (clique weights, counts)
# runs from its largest value down and marks a surviving feature with death
# 0; an ascending one (distances) marks it with death Inf. Either way the
# bar of a surviving feature reaches the end of the filtration.
.ph_barcode <- function(x) {
  bars <- hg_get(x)
  if (nrow(bars) == 0L) .ho_bad_input("the persistent homology holds no feature to plot")
  descending <- identical(x$mode, "clique")
  thresholds <- x$thresholds[is.finite(x$thresholds)]
  last <- if (descending) min(thresholds) else max(thresholds)
  bars$alive <- if (descending) bars$death == 0 else !is.finite(bars$death)
  bars$end <- ifelse(bars$alive, last, bars$death)
  logged <- descending && min(c(bars$birth, bars$end)) > 0
  position <- if (logged) log10 else identity
  bars$from <- position(bars$birth)
  bars$to <- position(bars$end)
  bars$length <- abs(bars$to - bars$from)
  bars <- bars[.ho_order(bars$dimension, -bars$length, -bars$birth), , drop = FALSE]
  bars$bar <- stats::ave(seq_len(nrow(bars)), bars$dimension, FUN = seq_along)
  bars$panel <- factor(sprintf("dimension %d", bars$dimension),
                       levels = sprintf("dimension %d", .ho_sort(unique(bars$dimension))))
  # a feature born at the last value has no length: a point marks it
  instant <- bars[bars$length <= 0, , drop = FALSE]
  finite <- bars[!bars$alive & bars$length > 0, , drop = FALSE]
  alive <- bars[bars$alive & bars$length > 0, , drop = FALSE]
  plot <- ggplot2::ggplot(bars, ggplot2::aes(y = .data$bar)) +
    ggplot2::geom_segment(data = finite, ggplot2::aes(x = .data$from, xend = .data$to,
                                                      yend = .data$bar),
                          colour = "#0072B2", linewidth = 1.4) +
    ggplot2::geom_segment(data = alive, ggplot2::aes(x = .data$from, xend = .data$to,
                                                     yend = .data$bar),
                          colour = "#0072B2", linewidth = 1.4,
                          arrow = grid::arrow(length = grid::unit(0.12, "inches"),
                                              type = "closed")) +
    ggplot2::geom_point(data = instant, ggplot2::aes(x = .data$from),
                        colour = "#0072B2", size = 2) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$panel), scales = "free_y",
                        space = "free_y") +
    ggplot2::scale_y_reverse(breaks = NULL) +
    ggplot2::labs(y = NULL, title = "Persistence barcode",
                  subtitle = "One bar per feature; an arrow marks a feature alive at the end, a point one born there") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.text.y = ggplot2::element_text(angle = 0))
  if (logged) {
    span <- range(c(bars$from, bars$to))
    if (diff(span) < 1) {
      limits <- range(c(bars$birth, bars$end))
      breaks <- pretty(limits, n = 4)
      breaks <- breaks[breaks >= limits[1L] & breaks <= limits[2L]]
      if (length(breaks) < 2L) breaks <- unique(limits)
    } else {
      breaks <- 10^seq(ceiling(span[1L]), floor(span[2L]))
    }
    plot + ggplot2::scale_x_reverse(breaks = log10(breaks),
                                    labels = format(breaks, big.mark = ",", scientific = FALSE, trim = TRUE)) +
      ggplot2::labs(x = "filtration value (logarithmic, decreasing)")
  } else if (descending) {
    plot + ggplot2::scale_x_reverse() + ggplot2::labs(x = "filtration value (decreasing)")
  } else {
    plot + ggplot2::labs(x = "filtration value")
  }
}

# A higher-order network as the probabilities of the next state from each
# memory node: the weights summed over the memory nodes of each next state,
# rows grouped by the state a memory node ends in, then by memory length.
.hon_plot <- function(x, state = NULL) {
  weights <- as.matrix(x$weights)
  nodes <- rownames(weights)
  .hon_check_states(x$first_order_states)
  path <- .hoc_node_paths(nodes)
  current <- vapply(path, \(p) p[[length(p)]], character(1L))
  states <- .ho_sort(unique(current))
  if (!is.null(state)) {
    if (!is.character(state) || !length(state) || anyNA(state)) {
      .ho_bad_input("`state` must be a non-empty character vector without missing values")
    }
    unknown <- setdiff(state, states)
    if (length(unknown)) {
      .ho_bad_input(sprintf("unknown state%s %s; the states are %s",
                            if (length(unknown) > 1L) "s" else "",
                            paste0("`", unknown, "`", collapse = ", "),
                            paste(states, collapse = ", ")))
    }
  }
  following <- t(rowsum(t(weights), current[match(colnames(weights), nodes)]))
  rows <- .ho_order(current, lengths(path), nodes)
  if (!is.null(state)) rows <- rows[current[rows] %in% state]
  shown <- following[rows, , drop = FALSE]
  shown <- shown[, colSums(shown) > 0, drop = FALSE]
  if (!ncol(shown)) .ho_bad_input("the selected states have no outgoing transitions to plot")
  shown <- shown[, .ho_sort(colnames(shown)), drop = FALSE]
  shown[shown <= 0] <- NA_real_
  heat <- cograph::plot_heatmap(shown, colors = c("#FFFFFF", "#0072B2"),
                                limits = c(0, 1), na_color = "white",
                                show_values = TRUE, value_digits = 2,
                                value_size = 3, axis_text_size = 9,
                                legend_title = "probability", xlab = "next state",
                                ylab = "memory node", axis_text_angle = 45)
  heat$coordinates <- ggplot2::coord_cartesian(expand = FALSE)
  heat
}

# Markov stability: one panel of bars per measure, states in the order of
# their stationary share (the axis names them, so the bars share one
# colour); or the first-passage matrix as a heatmap through cograph.
.hms_plot <- function(x, what, ...) {
  if (identical(what, "passage_time")) {
    passage <- hg_get(x, what = "passage_time")
    states <- hg_get(x)$state
    steps <- matrix(NA_real_, length(states), length(states),
                    dimnames = list(states, states))
    steps[cbind(match(passage$from, states), match(passage$to, states))] <-
      passage$steps
    return(cograph::plot_heatmap(steps, colors = c("#FFFFFF", "#0072B2"),
                                 show_values = TRUE, value_digits = 1,
                                 legend_title = "steps", xlab = "to",
                                 ylab = "from", axis_text_angle = 45, ...))
  }
  table <- hg_get(x)
  measures <- c(persistence = "persistence", stationary = "stationary share",
                return_time = "return time", sojourn_time = "sojourn time",
                avg_time_to_others = "steps to the others",
                avg_time_from_others = "steps from the others")
  long <- do.call(rbind, lapply(names(measures), \(m) {
    data.frame(state = table$state, measure = measures[[m]],
               value = table[[m]], stringsAsFactors = FALSE)
  }))
  long$state <- factor(long$state,
                       levels = table$state[.ho_order(table$stationary)])
  long$measure <- factor(long$measure, levels = unname(measures))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$value, y = .data$state)) +
    ggplot2::geom_col(fill = "#0072B2", width = 0.7) +
    ggplot2::facet_wrap(ggplot2::vars(.data$measure), scales = "free_x",
                        ncol = 3) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 12)
}
