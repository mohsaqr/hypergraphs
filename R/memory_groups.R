# ---- Group models of memory networks ----
#
# hon(group =) splits the sequences by a grouping and estimates one memory
# network per group. The group model keeps each group's data and the
# estimation settings, so hg_compare() and hg_bootstrap() work from it
# without the caller splitting the data.

# Split sequence data by a grouping: a column name of a data frame, or one
# label per sequence (per row of a data frame, per element of a list).
.hon_split_groups <- function(data, group) {
  # one sequence per row: a character matrix and the sequence data of a
  # model object are split as the wide data frame they are read as, so a
  # label is given per sequence, not per cell
  if (inherits(data, "netobject_group")) {
    .thg_bad_input(paste0("a `netobject_group` is already grouped; pass ",
                          "its sequences with `group =` instead"))
  }
  if (inherits(data, c("netobject", "tna", "cograph_network"))) {
    data <- .ho_model_sequences(data)
  }
  # a character matrix holds nothing but positions
  if (is.matrix(data) && !is.numeric(data)) {
    data <- .ho_mark_positions(as.data.frame(data, stringsAsFactors = FALSE))
  }
  if (is.data.frame(data) && is.character(group) && length(group) == 1L &&
      group %in% names(data)) {
    labels <- data[[group]]
    parts <- split(data, as.character(labels))
    # a wide data frame would read the group column as a state
    parts <- lapply(parts, \(d) d[setdiff(names(d), group)])
  } else {
    # a data frame is split by row: one row per sequence of a wide frame,
    # one per event of a long table
    unit <- if (is.data.frame(data)) "row of `data`" else "sequence"
    n_seq <- if (is.data.frame(data)) nrow(data) else length(data)
    if (length(group) != n_seq) {
      .thg_bad_input(sprintf(paste0(
        "`group` must name a column of `data` or give one label per %s ",
        "(%d here)"), unit, n_seq))
    }
    labels <- group
    parts <- split(data, as.character(labels))
  }
  if (anyNA(labels)) .thg_bad_input("`group` has missing labels")
  if (length(parts) < 2L) .thg_bad_input("`group` defines fewer than 2 groups")
  parts
}

.hon_group <- function(data, group, max_order, min_freq, collapse_repeats,
                       method, action, actor, time, session, time_threshold,
                       timezone) {
  parts <- .hon_split_groups(data, group)
  if (!is.null(action) && is.data.frame(data) &&
      (!is.null(actor) || (!is.null(session) && !isFALSE(session)) || !is.null(time))) {
    # Splitting rows first can connect events across an intervening group.
    # Run the same session and time-gap logic on labels before fitting.
    labels <- if (is.character(group) && length(group) == 1L &&
                  group %in% names(data)) data[[group]] else group
    .ho_check_long_columns(data, action, actor, time, if (isFALSE(session)) NULL else session)
    tagged <- data
    tagged[[action]] <- paste0("group", match(labels, unique(labels)))
    paths <- suppressMessages(.ho_sequence_input(
      tagged, action = action, actor = actor, time = time, session = session,
      time_threshold = time_threshold, timezone = timezone))
    if (any(apply(paths, 1L, function(path) length(unique(path[!is.na(path)])) > 1L))) {
      .ho_bad_input(paste0("`group` must be constant within each sequence. ",
                           "Give separate sessions distinct identifiers with `session`."))
    }
  }
  args <- list(max_order = max_order, min_freq = min_freq,
               collapse_repeats = collapse_repeats, method = method,
               action = action, actor = actor, time = time,
               session = session, time_threshold = time_threshold,
               timezone = timezone)
  fits <- lapply(parts, \(d) do.call(hon, c(list(d), args)))
  structure(fits, class = c("hypergraphs_memory_group", "list"), data = parts,
            args = args,
            group = if (is.character(group) && length(group) == 1L) group)
}

#' @rdname hg_get.hypergraphs_memory_group
#' @param x A grouped [hon()] fit or its grouped [hg_bootstrap()] result.
#' @param n Number of rows of the default table to print. Default `10`.
#' @return `print()` returns `x` invisibly.
#' @export
print.hypergraphs_memory_group <- function(x, n = 10L, ...) {
  .ho_cat(sprintf("Memory networks by %s: %d groups (%s)\n",
                  attr(x, "group") %||% "group", length(x),
                  paste(sprintf("%s: %s", names(x),
                                vapply(x, \(fit) .ho_n(as.integer(fit$n_trajectories),
                                                       "sequence"),
                                       character(1L))),
                        collapse = ", ")))
  .ho_print_table(x, n)
  invisible(x)
}

#' Extract tables from grouped memory networks and bootstrap results
#'
#' Filter and rank rows separately within each group, then combine the
#' resulting tables into a single data frame with a leading `group`
#' column.
#'
#' @param ... Ignored by `print()`. For [hg_get()], arguments are applied
#'   separately to each group's fitted object.
#'
#'   **Grouped memory networks and bootstrap results**
#'   \describe{
#'     \item{`what`}{Table to return. For [hg_get.net_hon()], choose
#'       `"rules"` (default), `"nodes"`, or `"pathways"`. For
#'       [hg_get.hypergraphs_bootstrap()], use `"edges"` (default).}
#'     \item{`order_min`}{Minimum order of rules or bootstrap edges to
#'       retain. By default, all orders are included.}
#'     \item{`sort_by`}{Variable used to rank rows within each group.
#'       Use `"count"` or `"probability"` for rules and bootstrap edges,
#'       or `"support"` for bootstrap edges. By default, the original
#'       row order is retained.}
#'     \item{`top`}{Maximum number of rows to retain per group after
#'       filtering and sorting. By default, all rows are retained.}
#'     \item{`min_support`}{Minimum bootstrap support required to retain
#'       an edge, ranging from 0 to 1. By default, all edges are included.}
#'     \item{`min_count`}{Minimum rule count for pathways. Defaults to `1`.}
#'     \item{`min_prob`}{Minimum rule probability for pathways.
#'       Defaults to `0`.}
#'     \item{`order`}{A single context order for which to return pathways.
#'       By default, all context orders are included.}
#'   }
#' @return A data frame with a leading `group` column, followed by the
#'   columns of the requested table.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b"), c("a", "b", "c", "a", "b"),
#'              c("x", "b", "d", "x", "b"), c("x", "b", "d", "x", "b"))
#' by_group <- hon(seqs, group = c("g1", "g1", "g2", "g2"), max_order = 2)
#' by_group
#' hg_get(by_group, top = 3)
#' @export
hg_get.hypergraphs_memory_group <- function(x, ...) {
  tables <- lapply(names(x), \(g) {
    t <- hg_get(x[[g]], ...)
    data.frame(group = rep(g, nrow(t)), t, stringsAsFactors = FALSE,
               check.names = FALSE)
  })
  out <- do.call(rbind, tables)
  rownames(out) <- NULL
  out
}

#' Compare higher-order rules between two groups
#'
#' Tests whether the conditional probabilities of higher-order rules differ
#' between two groups of sequences. Rules are extracted from the pooled data.
#' For each rule, the test statistic is the absolute difference between the
#' conditional probabilities in the two groups. The null distribution is
#' obtained by permuting group labels across sequences. Rule-level p-values
#' are adjusted using the Benjamini-Hochberg procedure. A global test combines
#' the absolute differences, weighted by pooled rule counts.
#'
#' If the context of a rule is not observed in one group, its probability
#' difference (`diff`) is undefined (`NA`) rather than zero. The global
#' statistic is the pooled-count-weighted mean absolute difference across
#' comparable rules, defined as rules whose context is observed in both
#' groups. In each permutation, comparable rules whose context is absent
#' from either permuted group are excluded from the mean. If the groups
#' share no contexts, the global statistic and its p-value are `NA`, and
#' a `hypergraphs_undefined_statistic` warning is issued.
#'
#' The permutation test assumes that sequences are exchangeable. If a person
#' contributes multiple sessions, those sessions may be assigned to different
#' groups during permutation. For a person-level comparison, use one
#' independent sequence per person.
#'
#' Counts are computed once for each sequence and combined by weighted
#' aggregation in each permutation. Permutations are generated before
#' parallel processing, so `parallel = TRUE` produces the same results
#' as serial processing with the same `seed`. For each rule, only permutations
#' in which its context is observed in both groups are used. The number of
#' valid permutations is recorded in `n_perm_used`.
#'
#' @param x A grouped model created by [hon()] with the `group` argument.
#'   The estimation settings (`max_order`, `min_freq`, `collapse_repeats`)
#'   and the data for each group are obtained from this model.
#' @param groups Character vector of length two specifying the groups to
#'   compare. May be omitted if the model contains exactly two groups.
#' @param n_perm Integer of at least 2 specifying the number of label
#'   permutations. Defaults to `1000`.
#' @param alpha Significance level used to determine the `significant` flag
#'   from the adjusted p-values. Defaults to `0.05`.
#' @inheritParams hg_bootstrap
#' @param ... Must be empty. Arguments specific to the hypergraph method
#'   ([hg_compare.net_hg()]) cause a `hypergraphs_bad_input` error.
#' @return An object of class `hypergraphs_comparison`, with `print`,
#'   `summary` and `plot` methods. [hg_get()] returns a rule table with
#'   one row per pooled rule and columns `from`, `to`, `order`, `count`,
#'   group-specific counts and probabilities (with column names derived
#'   from the group names), `diff` (the probability in the first group
#'   minus that in the second), `p_value`, `p_adj` (Benjamini-Hochberg
#'   adjusted p-value), `significant` and `n_perm_used`. Use
#'   `significant = TRUE` to return only significant rules.
#'   Calling `hg_get(comparison, what = "global")` on the comparison object
#'   returns the global test, whose `statistic` is the pooled-count-weighted
#'   mean absolute probability difference across rules estimated in both
#'   groups.
#' @examples
#' set.seed(1)
#' first_order <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
#'                          simplify = FALSE)
#' second_order <- replicate(6, rep(c("a", "b", "c", "b"), 3),
#'                           simplify = FALSE)
#' by_group <- hon(c(first_order, second_order),
#'                 group = rep(c("first", "second"), each = 6), max_order = 2)
#' comparison <- hg_compare(by_group, n_perm = 99, seed = 1)
#' comparison
#' hg_get(comparison, sort_by = "p_adj", top = 6)
#' @seealso [hon()], [hg_bootstrap()], [markov_order()], [hg_compare()]
#' @export
hg_compare.hypergraphs_memory_group <- function(x, groups = NULL,
                                                n_perm = 1000L, alpha = 0.05,
                                                parallel = FALSE,
                                                n_cores = 2L, seed = NULL,
                                                ...) {
  .ho_no_dots(..., .for = "a group model of memory networks")
  if (!inherits(x, "hypergraphs_memory_group")) {
    .thg_bad_input(paste0("`x` must be a group model: ",
                          "hon(data, ..., group = <column or labels>)"))
  }
  available <- names(x)
  if (is.null(groups)) {
    if (length(available) != 2L) {
      .thg_bad_input(sprintf(
        "the model has %d groups (%s); choose two with `groups =`",
        length(available), paste(available, collapse = ", ")))
    }
    groups <- available
  }
  groups <- as.character(groups)
  if (length(groups) != 2L || anyDuplicated(groups) ||
      !all(groups %in% available)) {
    .thg_bad_input(sprintf("`groups` must be two of: %s",
                           paste(available, collapse = ", ")))
  }
  parts <- attr(x, "data")
  args <- attr(x, "args")
  .hg_compare_pair(parts[[groups[1L]]], parts[[groups[2L]]],
                   n_perm = n_perm, alpha = alpha,
                   max_order = args$max_order, min_freq = args$min_freq,
                   collapse_repeats = args$collapse_repeats,
                   action = args$action, actor = args$actor,
                   time = args$time, session = args$session,
                   time_threshold = args$time_threshold,
                   timezone = args$timezone,
                   names = groups, parallel = parallel, n_cores = n_cores,
                   seed = seed)
}

#' @rdname hg_get.hypergraphs_memory_group
#' @export
print.hypergraphs_bootstrap_group <- function(x, n = 10L, ...) {
  .ho_cat(sprintf("Memory-network bootstrap by group: %d groups, %d replicates each\n",
                  length(x), x[[1L]]$n_boot))
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.hypergraphs_bootstrap_group <- function(object, ...) .ho_summary(object)

#' @rdname result-summary
#' @export
summary.hypergraphs_memory_group <- function(object, ...) .ho_summary(object)

#' @rdname hg_get.hypergraphs_memory_group
#' @export
hg_get.hypergraphs_bootstrap_group <- function(x, ...) hg_get.hypergraphs_memory_group(x, ...)

#' Plot bootstrap results for one group of a memory network
#'
#' Draws a forest plot of the bootstrap results for a selected group using
#' [plot.hypergraphs_bootstrap()].
#'
#' @param x A `hypergraphs_bootstrap_group` object obtained by applying
#'   [hg_bootstrap()] to a grouped model created by [hon()] with the
#'   `group` argument.
#' @param group Name of the group to plot. May be omitted if the bootstrap
#'   object contains only one group. Otherwise, a group must be specified.
#'   A missing required group or an unknown group name causes a
#'   `hypergraphs_bad_input` error.
#' @param top Integer specifying the number of edges to display, selected
#'   in decreasing order of count. Defaults to `20`.
#' @param ... Additional arguments passed to [plot.hypergraphs_bootstrap()].
#' @return Invisibly returns the ggplot object for the selected group.
#' @examples
#' seqs <- list(c("a", "b", "c", "a", "b"), c("a", "b", "c", "a", "b"),
#'              c("x", "b", "d", "x", "b"), c("x", "b", "d", "x", "b"))
#' by_group <- hon(seqs, group = c("g1", "g1", "g2", "g2"), max_order = 2)
#' boot <- hg_bootstrap(by_group, n_boot = 20, seed = 1)
#' plot(boot, group = "g2", top = 5)
#' @export
plot.hypergraphs_bootstrap_group <- function(x, group = NULL, top = 20L, ...) {
  available <- names(x)
  if (is.null(group)) {
    if (length(available) != 1L) {
      .thg_bad_input(sprintf(
        "the bootstrap has %d groups; choose one with `group =` (%s)",
        length(available), paste(available, collapse = ", ")))
    }
    group <- available
  }
  if (!(is.character(group) && length(group) == 1L && !is.na(group) &&
        group %in% available)) {
    .thg_bad_input(sprintf("`group` must be one of: %s",
                           paste(available, collapse = ", ")))
  }
  plot(x[[group]], top = top, ...)
}
