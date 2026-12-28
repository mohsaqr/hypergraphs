# ---------------------------------------------------------------------------
# hg_compare() on a hypergraph: permutation and cluster-bootstrap comparison
# of node centralities between two groups of hyperedges
# ---------------------------------------------------------------------------

#' Compare node centralities between two groups of hyperedges
#'
#' Tests whether the centrality of each node differs between two groups of
#' hyperedges, such as messages from high and low performers. The hyperedges
#' in each group form a separate hypergraph in which node centralities are
#' computed. The test statistic is the difference in centrality between
#' the first and second groups. Permutation tests provide p-values, and
#' bootstrapping provides confidence intervals.
#'
#' **Measures.** Three centrality measures are available:
#'
#' - `"degree"`: the proportion of hyperedges in a group that contain
#'   the node.
#' - `"clique"`: clique-motif eigenvector centrality, scaled to unit length.
#' - `"pagerank"`: EDVW hypergraph PageRank, scaled to sum to one.
#'
#' The clique and PageRank centralities are those of [hg_centrality()].
#' PageRank is iterated further here, to a tolerance of `1e-12`, so that two
#' scores can be compared; its values agree with [hg_centrality()] to about
#' seven decimal places.
#'
#' All three measures are normalized within each group so that differences
#' in centrality do not simply reflect differences in the number of
#' hyperedges. The unnormalized measures available in [hg_centrality()]
#' are therefore not supported. A node that does not occur in any
#' hyperedge of a group receives a centrality value of zero in that group.
#'
#' **Permutation tests.** The permutation procedure accounts for nested
#' data structures, such as messages nested within prompts and prompts
#' nested within students. The `unit` argument identifies the units to
#' which group labels are assigned, and `cluster` identifies independent
#' clusters.
#'
#' The permutation scheme depends on the grouping structure:
#'
#' - If group labels vary within clusters, unit labels are permuted within
#'   each cluster, preserving its group composition. Clusters containing
#'   units from only one group contribute no permutation variation.
#' - If group labels are constant within every cluster, group labels are
#'   permuted among clusters.
#' - If `cluster` is `NULL`, group labels are permuted freely among units.
#'
#' The permutation p-value is calculated as
#' `(1 + extreme) / (n_perm + 1)`, where `extreme` is the number of
#' permuted statistics at least as extreme as the observed statistic.
#' P-values for all nodes and measures are adjusted jointly using the
#' Benjamini-Hochberg method. This procedure extends permutation-based
#' comparisons of network centralities to hypergraphs.
#'
#' **Confidence intervals.** Percentile confidence intervals are obtained
#' by resampling clusters with replacement, or units if `cluster` is
#' `NULL`. Each sampled cluster or unit retains all of its hyperedges.
#' Bootstrap samples in which either group contains no hyperedges are
#' omitted. The warning `hypergraphs_undefined_statistic` reports the
#' number of omitted samples, and `n_boot_used` records the number of
#' retained samples.
#'
#' @param x A hypergraph (`net_hg`) with the hyperedge attributes specified
#'   by `group`, `cluster` and `unit`. Such attributes can be supplied to
#'   [hypergraph()] through additional columns of a membership table,
#'   provided that their values are constant within each hyperedge. They
#'   can be retrieved using [hg_get()] with `what = "edge_data"`.
#' @param group Character string specifying the hyperedge attribute that
#'   defines the groups.
#' @param groups Character vector of length two specifying the groups to
#'   compare. Differences are calculated as the first group minus the
#'   second. May be omitted if `group` has exactly two distinct values.
#' @param cluster Character string specifying the hyperedge attribute that
#'   identifies independent clusters, such as students. The default,
#'   `NULL`, specifies no clustering.
#' @param unit Character string specifying the hyperedge attribute that
#'   identifies units sharing a group label, such as prompts containing
#'   several messages. If `NULL` (the default), each hyperedge is treated
#'   as a separate unit. Group labels must be constant within each unit,
#'   and each unit must belong to a single cluster.
#' @param type Character vector specifying the centrality measures to
#'   compare. Any combination of `"degree"`, `"clique"` and `"pagerank"`.
#'   Defaults to all three measures.
#' @param n_perm,n_boot Number of label permutations and bootstrap samples,
#'   respectively. Both must be integers greater than or equal to two.
#'   Default to `1000` each.
#' @param level Confidence level for the bootstrap intervals. Defaults
#'   to `0.95`.
#' @param alpha Significance level applied to the adjusted p-values to
#'   determine the `significant` flag. Defaults to `0.05`.
#' @param damping PageRank damping factor, as in [hg_centrality()]. At
#'   most `0.9998` when PageRank is compared: closer to 1 its scores are not
#'   computed precisely enough to tell two groups apart.
#'   Defaults to `0.85`.
#' @param seed `NULL` or a single integer-valued number. The caller's
#'   random number generator state is restored on exit.
#' @param ... Must be empty. Supplying an argument supported only by the
#'   memory-network method raises `hypergraphs_bad_input`.
#' @return An object of class `hypergraphs_hg_comparison`, with `print`,
#'   `summary` and `plot` methods. Use [hg_get()] to retrieve the results
#'   as a table with one row per node and centrality measure and the
#'   following columns:
#'
#'   - `node`: node identifier.
#'   - `measure`: centrality measure.
#'   - Two columns named after the groups, containing the node's
#'     centrality in each group.
#'   - `diff`: centrality in the first group minus centrality in the
#'     second group. A difference within the precision of the two scores
#'     is `0`: their rounding error, and for PageRank also the error that
#'     its iteration leaves (about `1e-11` at the default damping).
#'   - `lower`, `upper`: lower and upper bootstrap confidence limits.
#'   - `p_value`: permutation p-value.
#'   - `p_adj`: Benjamini-Hochberg-adjusted p-value.
#'   - `significant`: whether the adjusted p-value is below `alpha`.
#'   - `higher`: the name of the group with the higher centrality, or
#'     `"equal"` if `diff` is `0`.
#'
#'   An error of class `hypergraphs_bad_input` is raised if a specified
#'   attribute is missing, `groups` does not identify two groups defined
#'   by `group`, group labels vary within a unit, or a unit spans multiple
#'   clusters. Hyperedges with missing group labels are excluded with
#'   the warning `hypergraphs_dropped_rows`.
#' @examples
#' moves <- data.frame(
#'   message = rep(paste0("m", 1:16), each = 2),
#'   code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
#'            "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
#'            "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
#'            "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
#'   student = rep(paste0("s", 1:4), each = 8),
#'   level = rep(c("high", "high", "low", "low"), 8)
#' )
#' messages <- hypergraph(moves, node = "code", hyperedge = "message")
#' comparison <- hg_compare(messages, group = "level", cluster = "student",
#'                          n_perm = 99, n_boot = 99, seed = 1)
#' comparison
#' hg_get(comparison, measure = "degree")
#' @seealso [hg_centrality()], [hg_compare()]
#' @export
hg_compare.net_hg <- function(x, group, groups = NULL, cluster = NULL,
                              unit = NULL,
                              type = c("degree", "clique", "pagerank"),
                              n_perm = 1000L, n_boot = 1000L, level = 0.95,
                              alpha = 0.05, damping = 0.85, seed = NULL,
                              ...) {
  .ho_no_dots(..., .for = "a hypergraph")
  .thg_check_hg(x)
  if (missing(group)) {
    .thg_bad_input("`group` must name the hyperedge attribute that defines the groups")
  }
  measures <- c("degree", "clique", "pagerank")
  if (!is.character(type) || !length(type) || anyNA(type) ||
      !all(type %in% measures) || anyDuplicated(type) > 0L) {
    .thg_bad_input(sprintf("`type` must name each measure once, among: %s",
                           paste(measures, collapse = ", ")))
  }
  n_perm <- .ho_check_count(n_perm, "n_perm", min = 2)
  n_boot <- .ho_check_count(n_boot, "n_boot", min = 2)
  level <- .ho_check_number(level, "level", min = 0, max = 1)
  alpha <- .ho_check_number(alpha, "alpha", min = 0, max = 1)
  if (level <= 0 || level >= 1) .thg_bad_input("`level` must lie strictly between 0 and 1")
  if (alpha <= 0 || alpha >= 1) .thg_bad_input("`alpha` must lie strictly between 0 and 1")
  damping <- .ho_check_number(damping, "damping", min = 0, max = 1)
  # the iteration leaves a PageRank score within tol * damping / (1 - damping)
  # of its limit, which passes 1e-8 beyond this damping: every difference
  # between two groups would then lie within the precision of the scores
  if ("pagerank" %in% type && damping > 0.9998) {
    .thg_bad_input(paste0(
      "`damping` must be at most 0.9998 when PageRank is compared: closer ",
      "to 1 its scores are not computed precisely enough to tell two ",
      "groups apart"))
  }
  .ho_check_seed(seed)

  design <- .hg_cmp_design(x, group, groups, cluster, unit)
  groups <- design$groups
  reserved <- c("node", "measure", "diff", "lower", "upper", "p_value",
                "p_adj", "significant", "higher")
  if (any(groups %in% reserved)) {
    .thg_bad_input(sprintf("a group may not be called %s",
                           paste(intersect(groups, reserved), collapse = ", ")))
  }
  edges <- design$edges
  b <- .thg_binary(x$incidence[, edges, drop = FALSE])
  nodes <- .ho_sort(x$nodes[as.numeric(Matrix::rowSums(b)) > 0])
  score <- function(idx) .hg_cmp_scores(x, idx, nodes, type, damping)
  difference <- function(labels) {
    first <- edges[labels == groups[1L]]
    second <- edges[labels == groups[2L]]
    if (!length(first) || !length(second)) return(NULL)
    score(first) - score(second)
  }

  .ho_local_seed(seed)
  value_1 <- score(edges[design$labels == groups[1L]])
  value_2 <- score(edges[design$labels == groups[2L]])
  observed <- value_1 - value_2

  permuted <- vapply(seq_len(n_perm), \(r) {
    difference(.hg_cmp_shuffle(design))
  }, observed)
  # one tolerance per measure, the precision its scores are computed to:
  # a permuted difference that equals the observed one up to that precision
  # is as extreme as it, and a difference within it is 0
  scale <- vapply(seq_along(type), \(j) {
    max(0, abs(value_1[, j]), abs(value_2[, j]))
  }, numeric(1L))
  tolerance <- matrix(.hg_cmp_precision(type, scale, length(nodes), damping),
                      length(nodes), length(type), byrow = TRUE)
  # the degree share of a node is one division of its own count, so its
  # precision is that of its own value, not of the largest share
  own <- type == "degree"
  tolerance[, own] <- 100 * .Machine$double.eps *
    pmax(abs(value_1[, own]), abs(value_2[, own]))
  # vapply and simplify2array drop the dimensions of a 1 by 1 score.
  dim(permuted) <- c(dim(observed), n_perm)
  extreme <- rowSums(abs(permuted) >= c(abs(observed) - tolerance), dims = 2L)
  p_value <- (1 + extreme) / (n_perm + 1)

  draws <- lapply(seq_len(n_boot), \(r) .hg_cmp_resample(design))
  boot <- lapply(draws, \(d) {
    first <- d$edges[d$labels == groups[1L]]
    second <- d$edges[d$labels == groups[2L]]
    if (!length(first) || !length(second)) return(NULL)
    score(first) - score(second)
  })
  used <- !vapply(boot, is.null, logical(1L))
  if (sum(used) < 2L) {
    .thg_bad_input(paste0("fewer than two bootstrap draws hold both groups: ",
                          "the groups share too few clusters to resample"))
  }
  if (!all(used)) {
    warning(warningCondition(sprintf(
      "%d of %d bootstrap draws hold only one group and are left out of the intervals",
      sum(!used), n_boot), class = "hypergraphs_undefined_statistic", call = NULL))
  }
  boot <- simplify2array(boot[used])
  dim(boot) <- c(dim(observed), sum(used))
  # two scores equal up to their precision differ by 0, not by the rounding
  # error of their subtraction (-1.1e-16), in the observed difference and
  # in every draw its interval is read from. The tolerance has one cell per
  # node and measure and is recycled over the draws.
  boot[abs(boot) < c(tolerance)] <- 0
  tail_prob <- (1 - level) / 2
  lower <- apply(boot, c(1L, 2L), stats::quantile, probs = tail_prob,
                 names = FALSE)
  upper <- apply(boot, c(1L, 2L), stats::quantile, probs = 1 - tail_prob,
                 names = FALSE)

  diff <- as.vector(observed)
  diff[abs(diff) < c(tolerance)] <- 0
  table <- data.frame(
    node = rep(nodes, length(type)),
    measure = rep(type, each = length(nodes)),
    first = as.vector(value_1), second = as.vector(value_2),
    diff = diff, lower = as.vector(lower), upper = as.vector(upper),
    p_value = as.vector(p_value), stringsAsFactors = FALSE
  )
  names(table)[3:4] <- groups
  table$p_adj <- stats::p.adjust(table$p_value, method = "BH")
  table$significant <- table$p_adj < alpha
  table$higher <- ifelse(diff == 0, "equal",
                         ifelse(diff > 0, groups[1L], groups[2L]))

  structure(list(
    table = table, groups = groups, group = group, cluster = cluster,
    unit = unit, permuted = design$permuted, type = type,
    n_hyperedges = stats::setNames(
      c(sum(design$labels == groups[1L]), sum(design$labels == groups[2L])),
      groups),
    n_units = length(design$unit_ids), n_clusters = design$n_clusters,
    n_perm = n_perm, n_boot = n_boot, n_boot_used = sum(used),
    level = level, alpha = alpha
  ), class = "hypergraphs_hg_comparison")
}

# The design of a comparison: the hyperedges of the two groups (column
# indices of the incidence), their group labels, the unit and cluster each
# lies in, and how labels are permuted. Validates the attributes.
.hg_cmp_design <- function(x, group, groups, cluster, unit) {
  ed <- x$edge_data
  attributes <- setdiff(names(ed), "edge")
  check <- function(value, arg, null_ok) {
    if (is.null(value) && null_ok) return(invisible(NULL))
    if (!is.character(value) || length(value) != 1L || is.na(value) ||
        !value %in% attributes) {
      .thg_bad_input(sprintf(
        "`%s` must name one hyperedge attribute; the hypergraph has %s", arg,
        if (length(attributes)) paste(attributes, collapse = ", ") else "none"))
    }
  }
  check(group, "group", FALSE)
  check(cluster, "cluster", TRUE)
  check(unit, "unit", TRUE)
  row <- match(colnames(x$incidence), as.character(ed$edge))
  labels <- as.character(ed[[group]][row])
  available <- .ho_sort(unique(labels[!is.na(labels)]))
  if (is.null(groups)) {
    if (length(available) != 2L) {
      .thg_bad_input(sprintf(
        "`%s` has %d values (%s); choose two with `groups =`", group,
        length(available), paste(available, collapse = ", ")))
    }
    groups <- available
  }
  groups <- as.character(groups)
  if (length(groups) != 2L || anyNA(groups) || anyDuplicated(groups) ||
      !all(groups %in% available)) {
    .thg_bad_input(sprintf("`groups` must be two of: %s",
                           paste(available, collapse = ", ")))
  }
  if (anyNA(labels)) {
    warning(warningCondition(sprintf(
      "%d of %d hyperedges have no value of `%s` and are left out",
      sum(is.na(labels)), length(labels), group),
      class = "hypergraphs_dropped_rows", call = NULL))
  }
  edges <- which(!is.na(labels) & labels %in% groups)
  labels <- labels[edges]
  units <- if (is.null(unit)) colnames(x$incidence)[edges] else
    as.character(ed[[unit]][row][edges])
  clusters <- if (is.null(cluster)) rep("all", length(edges)) else
    as.character(ed[[cluster]][row][edges])
  if (anyNA(units) || anyNA(clusters)) {
    .thg_bad_input("`unit` and `cluster` must have a value on every hyperedge compared")
  }
  spread <- function(values, by) {
    any(tapply(values, by, \(v) length(unique(v))) > 1L)
  }
  if (spread(labels, units)) {
    .thg_bad_input(sprintf("`%s` must be constant within each `%s`", group, unit))
  }
  if (spread(clusters, units)) {
    .thg_bad_input(sprintf("each `%s` must lie in one `%s`", unit, cluster))
  }
  unit_ids <- unique(units)
  first <- match(unit_ids, units)
  unit_group <- labels[first]
  unit_cluster <- clusters[first]
  # Without explicit clusters the permutation has one stratum, but
  # the bootstrap must still draw the independent units separately.
  resampling_ids <- if (is.null(cluster)) units else clusters
  # the group constant within every cluster: the clusters carry the labels
  between <- !is.null(cluster) && !spread(unit_group, unit_cluster)
  list(groups = groups, edges = edges, labels = labels,
       unit_of_edge = match(units, unit_ids), unit_ids = unit_ids,
       unit_group = unit_group, unit_cluster = unit_cluster,
       cluster_of_edge = match(resampling_ids, unique(resampling_ids)),
       n_clusters = length(unique(resampling_ids)),
       permuted = if (between) "clusters" else if (is.null(cluster)) "units"
                  else "units within clusters")
}

# One permutation of the group labels of the compared hyperedges.
.hg_cmp_shuffle <- function(design) {
  unit_group <- design$unit_group
  shuffled <- if (identical(design$permuted, "clusters")) {
    cluster_ids <- unique(design$unit_cluster)
    cluster_group <- unit_group[match(cluster_ids, design$unit_cluster)]
    cluster_group[sample.int(length(cluster_group))][
      match(design$unit_cluster, cluster_ids)]
  } else {
    strata <- split(seq_along(unit_group), design$unit_cluster)
    out <- unit_group
    positions <- unlist(strata, use.names = FALSE)
    drawn <- unlist(lapply(strata, \(s) s[sample.int(length(s))]),
                    use.names = FALSE)
    out[positions] <- unit_group[drawn]
    out
  }
  shuffled[design$unit_of_edge]
}

# One cluster-bootstrap draw: clusters drawn with replacement, each keeping
# all of its compared hyperedges with their own labels.
.hg_cmp_resample <- function(design) {
  by_cluster <- split(seq_along(design$edges), design$cluster_of_edge)
  drawn <- sample.int(length(by_cluster), replace = TRUE)
  rows <- unlist(by_cluster[drawn], use.names = FALSE)
  list(edges = design$edges[rows], labels = design$labels[rows])
}

# The measures of every node in the hypergraph made of the hyperedges `idx`
# (column indices, repeats allowed): a node x measure matrix, 0 for a node in
# no hyperedge of `idx`.
# The tolerance the PageRank scores of a comparison are iterated to.
# hg_centrality() stops at 1e-8, which leaves a score within about 6e-8 of
# its limit at the default damping. Two scores are told apart only beyond
# the precision they are computed to, so the comparison iterates further.
.hg_cmp_pagerank_tol <- 1e-12

# The largest difference that the computation of two equal scores of one
# measure can leave: rounding error, which grows with the number of nodes
# and with the size of the scores, and for PageRank also the distance of
# each score from its limit, at most tol * damping / (1 - damping).
.hg_cmp_precision <- function(type, scale, n_nodes, damping) {
  rounding <- 100 * n_nodes * .Machine$double.eps * scale
  iteration <- 2 * .hg_cmp_pagerank_tol * damping / (1 - damping)
  ifelse(type == "pagerank", pmax(rounding, iteration), rounding)
}

.hg_cmp_scores <- function(x, idx, nodes, type, damping) {
  incidence <- x$incidence[, idx, drop = FALSE]
  colnames(incidence) <- paste0("e", seq_along(idx))
  counts <- as.numeric(Matrix::rowSums(.thg_binary(incidence)))
  out <- matrix(0, length(nodes), length(type),
                dimnames = list(nodes, type))
  at <- match(x$nodes, nodes)
  inside <- !is.na(at)
  if ("degree" %in% type) {
    out[at[inside], "degree"] <- counts[inside] / length(idx)
  }
  centralities <- intersect(type, c("clique", "pagerank"))
  if (length(centralities)) {
    present <- counts > 0
    part <- x
    part$edge_data <- NULL
    part <- .thg_rebuild(part, incidence[present, , drop = FALSE], idx)
    cen <- .hg_centrality_fit(part, type = centralities, damping = damping,
                              tol = .hg_cmp_pagerank_tol, max_iter = 10000L)
    out[match(cen$node, nodes), centralities] <- as.matrix(cen[centralities])
  }
  out
}

# ---------------------------------------------------------------------------
# S3 methods: hypergraphs_hg_comparison
# ---------------------------------------------------------------------------

#' Extract results from a hypergraph comparison
#'
#' @param x An object of class `hypergraphs_hg_comparison`, returned by
#'   [hg_compare()] when applied to a hypergraph.
#' @param what `NULL` or `"nodes"`. Both return the node comparison table,
#'   with one row per node and centrality measure.
#' @param ... Must be empty. Unsupported arguments raise
#'   `hypergraphs_bad_input`.
#' @param measure Character vector specifying the centrality measures to
#'   retain. If `NULL` (the default), all measures are retained.
#' @param significant Logical. If `TRUE`, retain only rows with adjusted
#'   p-values below the significance level (`alpha`) of the comparison
#'   object. Defaults to `FALSE`.
#' @param sort_by Specifies the sorting order. One of `NULL` (the default),
#'   which sorts by measure and then node; `"abs_diff"`, which sorts by
#'   decreasing absolute difference; or `"p_adj"`, which sorts by
#'   increasing adjusted p-value. Ties are resolved by measure and then
#'   node.
#' @param top Integer specifying the maximum number of rows to return
#'   after filtering and sorting. If `NULL`, all remaining rows are
#'   returned.
#' @return A `data.frame` with one row per node and centrality measure.
#'   See [hg_compare.net_hg()] for a description of the columns.
#' @examples
#' moves <- data.frame(
#'   message = rep(paste0("m", 1:16), each = 2),
#'   code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
#'            "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
#'            "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
#'            "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
#'   student = rep(paste0("s", 1:4), each = 8),
#'   level = rep(c("high", "high", "low", "low"), 8)
#' )
#' messages <- hypergraph(moves, node = "code", hyperedge = "message")
#' comparison <- hg_compare(messages, group = "level", cluster = "student",
#'                          n_perm = 99, n_boot = 99, seed = 1)
#' hg_get(comparison, sort_by = "abs_diff", top = 3)
#' @export
hg_get.hypergraphs_hg_comparison <- function(x, what = NULL, ...,
                                             measure = NULL,
                                             significant = FALSE,
                                             sort_by = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_hg_comparison`")
  .ho_match_what(what, "nodes")
  if (!is.logical(significant) || length(significant) != 1L ||
      is.na(significant)) {
    .ho_bad_input("`significant` must be TRUE or FALSE")
  }
  out <- x$table
  if (!is.null(measure)) {
    if (!is.character(measure) || !length(measure) ||
        !all(measure %in% x$type)) {
      .ho_bad_input(sprintf("`measure` must be among: %s",
                            paste(x$type, collapse = ", ")))
    }
    out <- out[out$measure %in% measure, , drop = FALSE]
  }
  if (isTRUE(significant)) out <- out[out$significant, , drop = FALSE]
  if (!is.null(sort_by)) {
    sort_by <- .ho_match_what(sort_by, c("abs_diff", "p_adj"))
    key <- if (identical(sort_by, "abs_diff")) -abs(out$diff) else out$p_adj
    out <- out[.ho_order(key, match(out$measure, x$type), out$node), ,
               drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' Print a hypergraph comparison
#'
#' @param x An object of class `hypergraphs_hg_comparison`.
#' @param n Number of rows of the comparison table to print. Defaults
#'   to `10`.
#' @param ... Additional arguments. Ignored.
#' @return The input object `x`, invisibly.
#' @examples
#' moves <- data.frame(
#'   message = rep(paste0("m", 1:16), each = 2),
#'   code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
#'            "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
#'            "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
#'            "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
#'   student = rep(paste0("s", 1:4), each = 8),
#'   level = rep(c("high", "high", "low", "low"), 8)
#' )
#' messages <- hypergraph(moves, node = "code", hyperedge = "message")
#' print(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
#'                  seed = 1), n = 5)
#' @export
print.hypergraphs_hg_comparison <- function(x, n = 10L, ...) {
  .ho_cat(sprintf("Hypergraph comparison of `%s`: %s (%s) vs %s (%s)\n",
                  x$group, x$groups[1L], .ho_n(x$n_hyperedges[[1L]], "hyperedge"),
                  x$groups[2L], .ho_n(x$n_hyperedges[[2L]], "hyperedge")))
  .ho_cat(sprintf("  %d permutations of %s; %d of %d bootstrap draws (%g%% intervals)\n",
                  x$n_perm, x$permuted, x$n_boot_used, x$n_boot, 100 * x$level))
  .ho_cat(sprintf("  Significant (BH, alpha = %.2f): %d of %d node-measure pairs\n",
                  x$alpha, sum(x$table$significant), nrow(x$table)))
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.hypergraphs_hg_comparison <- function(object, ...) {
  tab <- object$table
  by_measure <- do.call(rbind, lapply(object$type, \(m) {
    d <- tab[tab$measure == m, , drop = FALSE]
    data.frame(measure = m, n_nodes = nrow(d),
               n_significant = sum(d$significant),
               max_abs_diff = max(abs(d$diff)), stringsAsFactors = FALSE)
  }))
  .ho_summary(object, list(by_measure = by_measure))
}

#' Plot a hypergraph comparison
#'
#' Plots the difference in centrality between the first and second groups
#' for each node, together with its bootstrap confidence interval.
#' Each centrality measure is displayed in a separate panel. Statistical
#' significance, based on Benjamini-Hochberg-adjusted p-values, is
#' indicated by both point color and shape.
#'
#' @param x An object of class `hypergraphs_hg_comparison`.
#' @param ... Additional arguments. Ignored.
#' @return A `ggplot` object, invisibly.
#' @examples
#' moves <- data.frame(
#'   message = rep(paste0("m", 1:16), each = 2),
#'   code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
#'            "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
#'            "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
#'            "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
#'   student = rep(paste0("s", 1:4), each = 8),
#'   level = rep(c("high", "high", "low", "low"), 8)
#' )
#' messages <- hypergraph(moves, node = "code", hyperedge = "message")
#' plot(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
#'                 seed = 1))
#' @export
plot.hypergraphs_hg_comparison <- function(x, ...) {
  d <- x$table
  d$node <- factor(d$node, levels = rev(.ho_sort(unique(d$node))))
  d$measure <- factor(d$measure, levels = x$type)
  d$sig_f <- factor(ifelse(d$significant, "significant", "not significant"),
                    levels = c("significant", "not significant"))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$diff, y = .data$node)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "#999999") +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper,
                   colour = .data$sig_f),
      width = 0.25, orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$sig_f,
                                     shape = .data$sig_f), size = 2.4) +
    ggplot2::scale_colour_manual(
      values = c(significant = "#D55E00", `not significant` = "#0072B2"),
      name = NULL, drop = FALSE) +
    ggplot2::scale_shape_manual(
      values = c(significant = 17, `not significant` = 16),
      name = NULL, drop = FALSE) +
    ggplot2::facet_wrap(~ measure, scales = "free_x") +
    ggplot2::labs(
      x = sprintf("Difference, %s minus %s (%g%% interval)",
                  x$groups[1L], x$groups[2L], 100 * x$level),
      y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
  print(p)
  invisible(p)
}
