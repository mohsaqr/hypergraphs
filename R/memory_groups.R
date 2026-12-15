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
  cat(sprintf("Memory networks by %s: %d groups (%s)\n",
              attr(x, "group") %||% "group", length(x),
              paste(sprintf("%s: %d sequences", names(x),
                            vapply(x, \(fit) as.integer(fit$n_trajectories),
                                   integer(1L))),
                    collapse = ", ")))
  .ho_print_table(x, n)
  invisible(x)
}

#' Tables of grouped memory networks and bootstraps
#'
#' Select and rank rows within each group, then stack the results with a
#' `group` column first.
#'
#' @param ... Ignored by `print()`. For [hg_get()], each group uses the
#'   options for its own fit.
#'
#'   **Grouped networks and bootstraps**
#'   \describe{
#'     \item{`what`}{For [hg_get.net_hon()], choose `"rules"` (default),
#'       `"nodes"` or `"pathways"`. For [hg_get.hypergraphs_bootstrap()], use
#'       `"edges"` (default).}
#'     \item{`order_min`}{Minimum order for rules and bootstrap edges
#'       (default all).}
#'     \item{`sort_by`}{Rank rules or bootstrap edges by `"count"` or
#'       `"probability"`, or edges by `"support"` (default original order).}
#'     \item{`top`}{Rows per group after filtering and sorting (default
#'       all).}
#'     \item{`min_support`}{Minimum bootstrap support from 0 to 1 (default
#'       all edges).}
#'     \item{`min_count`}{Minimum rule count for pathways (default `1`).}
#'     \item{`min_prob`}{Minimum rule probability for pathways (default
#'       `0`).}
#'     \item{`order`}{Single context order for pathways (default all).}
#'   }
#' @return A data.frame: `group`, then the columns of the requested table.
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

#' Compare the rules of two groups of a memory network
#'
#' Tests whether two groups of sequences differ in their higher-order rule
#' probabilities. The rule set is extracted from the pooled data of the two
#' groups; for every pooled rule the statistic is the absolute difference of
#' the two groups' conditional probabilities, and its null distribution
#' comes from permuting the group labels over sequences. Per-rule p-values
#' are Benjamini-Hochberg adjusted; a global test aggregates the rule
#' differences weighted by pooled counts.
#'
#' A rule whose context one group never observes has no difference (`diff`
#' is `NA`) and is not counted as zero. The global statistic is the
#' pooled-count-weighted mean absolute difference over the comparable
#' rules, those whose context both groups observe; in a permutation, a
#' comparable rule whose context one permuted group lacks is left out of
#' that permutation's mean. When no rule is comparable (the groups share no
#' context), the statistic and its p-value are `NA` and the warning
#' `hypergraphs_undefined_statistic` is raised.
#'
#' The permutation assumes exchangeable sequences. If one person contributes
#' several sessions, these sessions can move to different groups. Use one
#' independent sequence per person for a person-level comparison.
#'
#' Per-sequence counts are precomputed once and every permutation is a
#' weighted aggregation; permutations are drawn before any parallel work, so
#' `parallel = TRUE` reproduces the serial result under the same `seed`.
#' Rules whose context is unobserved in a group under some permutation
#' contribute only their valid permutations (`n_perm_used`).
#'
#' @param x A group model from [hon()] with `group`. The estimation settings
#'   (`max_order`, `min_freq`, `collapse_repeats`) and the data of each group
#'   are taken from it.
#' @param groups The two groups to compare, as a character vector of length
#'   2. May be omitted when the model has exactly two groups.
#' @param n_perm Integer >= 2. Label permutations. Default `1000`.
#' @param alpha Significance level for the `significant` flag on the
#'   adjusted p-values. Default `0.05`.
#' @inheritParams hg_bootstrap
#' @param ... Must be empty: an argument that only the hypergraph method
#'   ([hg_compare.net_hg()]) takes raises `hypergraphs_bad_input`.
#' @return An object of class `hypergraphs_comparison` with `print`,
#'   `summary` and `plot` methods. [hg_get()] returns its rule table, one
#'   row per pooled rule, with `from`, `to`, `order`, `count`, the two
#'   groups' counts and probabilities (columns named after the groups),
#'   `diff` (probability difference, first minus second), `p_value`, `p_adj`
#'   (Benjamini-Hochberg), `significant` and `n_perm_used`;
#'   `significant = TRUE` restricts it to the significant rules.
#'   `hg_get(x, what = "global")` returns the global test, whose `statistic`
#'   is the pooled-count-weighted mean absolute difference over the rules
#'   estimated in both groups.
#' @references
#' Xu, J., Wickramarathne, T. L., & Chawla, N. V. (2016). Representing
#' higher-order dependencies in networks. \emph{Science Advances} 2(5),
#' e1600028. \doi{10.1126/sciadv.1600028}
#'
#' Good, P. (2005). \emph{Permutation, Parametric and Bootstrap Tests of
#' Hypotheses} (3rd ed.). Springer.
#'
#' Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
#' rate. \emph{Journal of the Royal Statistical Society B}, 57(1), 289-300.
#' \doi{10.1111/j.2517-6161.1995.tb02031.x}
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
  cat(sprintf("Memory-network bootstrap by group: %d groups, %d replicates each\n",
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

#' Plot one group of a grouped memory-network bootstrap
#'
#' Draws the forest plot of [plot.hypergraphs_bootstrap()] for one group
#' of a bootstrap of a group model.
#'
#' @param x A `hypergraphs_bootstrap_group` from [hg_bootstrap()] on a group
#'   model from [hon()] with `group`.
#' @param group The name of the group to plot. May be omitted when the
#'   bootstrap has one group; otherwise required. A missing or unknown
#'   group raises `hypergraphs_bad_input`.
#' @param top Integer. Number of edges to show (by descending count).
#'   Default `20`.
#' @param ... Passed to [plot.hypergraphs_bootstrap()].
#' @return The ggplot object of that group's plot, invisibly.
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
