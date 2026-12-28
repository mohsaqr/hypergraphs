# ---------------------------------------------------------------------------
# hg_backbone(): the backbone of a hypergraph by minimum description length.
#
# A backbone is a subset of the hyperedges, the parents. Every other
# hyperedge, a child, is sent from one parent that it overlaps. The length of
# a parent p is H(p) = log L + log C(N, |p|), and the length of a child c
# sent from p is
#   H(c | p) = log L + log min(|p|, |c|) + log C(|p|, o) + log C(N - |p|, |c| - o)
# with o the size of their overlap, N the number of nodes and L the number of
# distinct hyperedge sizes. The backbone that is kept minimizes the sum.
#
# The search is the greedy "edge" scheme of the published method, written to
# the rules of its reference implementation: pairs are taken from the largest
# saving down, a saving is compared after rounding to five decimals of a nat,
# and equal savings are taken in the order of the member lists written as
# text. Lengths are in nats inside, as that rounding requires, and in bits in
# every result.
# ---------------------------------------------------------------------------

# log(x), and 0 for an x below 1e-10.
.hg_bb_log <- function(x) {
  out <- numeric(length(x))
  positive <- x >= 1e-10
  out[positive] <- log(x[positive])
  out
}

# The length of a weight under the prior of its role, in nats. `mean` is the
# prior mean of the role. A weight of 1 has length 0.
.hg_bb_weight_length <- function(weight, mean, prior) {
  length <- if (identical(prior, "poisson")) {
    rate <- mean - 1
    rate + (weight - 1) * .hg_bb_log(1 / rate) + lgamma(weight)
  } else {
    .hg_bb_log(mean) + (weight - 1) * .hg_bb_log(mean / (mean - 1))
  }
  length[weight == 1] <- 0
  length
}

# The member list of a hyperedge as text, with the node numbers at one width.
# The order of these keys decides every tie of the search. A hyperedge of one
# node is written "(i,)", so that it follows the longer lists that begin with
# the same node.
.hg_bb_keys <- function(members, n) {
  width <- nchar(n)
  vapply(members, function(nodes) {
    paste0("(", paste(formatC(nodes, width = width, flag = "0"),
                      collapse = ", "),
           if (length(nodes) == 1L) ",", ")")
  }, character(1L))
}

# The search without weights. A pair of hyperedges that share a node is one
# candidate. Each hyperedge is unchecked (1), paired and waiting for a third
# hyperedge to decide its role (2), a parent (3) or a child (4). The pairs
# are visited in a loop, because whether a pair is accepted depends on the
# roles that the pairs before it have set.
.hg_bb_search <- function(first, second, overlap, saving, size, rank, m) {
  parent <- integer(m)
  parent_overlap <- integer(m)
  partner <- integer(m)
  partner_overlap <- integer(m)
  good <- saving > 0
  status <- rep(1L, m)
  status[tabulate(as.integer(c(first[good], second[good])), m) == 0L] <- 3L
  todo <- which(good)
  todo <- todo[.ho_order(-round(saving[todo], 5),
                         -(size[first[todo]] - size[second[todo]]),
                         rank[first[todo]], rank[second[todo]])]
  unchecked <- sum(status == 1L)
  for (k in todo) {
    if (unchecked == 0L) break
    e1 <- first[k]
    e2 <- second[k]
    s1 <- status[e1]
    s2 <- status[e2]
    if (s1 == 4L || s2 == 4L || (s1 != 1L && s2 != 1L)) next
    if (s1 == 3L || s2 == 3L) {
      p <- if (s1 == 3L) e1 else e2
      child <- if (s1 == 3L) e2 else e1
      parent[child] <- p
      parent_overlap[child] <- overlap[k]
      status[child] <- 4L
      unchecked <- unchecked - 1L
    } else if (s1 == 2L || s2 == 2L) {
      # the paired hyperedge meets a third: it is the parent of both
      p <- if (s1 == 2L) e1 else e2
      child <- if (s1 == 2L) e2 else e1
      other <- partner[p]
      parent[c(child, other)] <- p
      parent_overlap[c(child, other)] <- c(overlap[k], partner_overlap[p])
      status[p] <- 3L
      status[c(child, other)] <- 4L
      partner[c(p, other)] <- 0L
      unchecked <- unchecked - 1L
    } else {
      status[c(e1, e2)] <- 2L
      partner[e1] <- e2
      partner[e2] <- e1
      partner_overlap[c(e1, e2)] <- overlap[k]
      unchecked <- unchecked - 2L
    }
  }
  # a pair that met no third hyperedge: the larger hyperedge is the parent,
  # and at equal size the one with the later key
  waiting <- which(status == 2L & rank < rank[pmax(partner, 1L)])
  larger <- size[waiting] > size[partner[waiting]]
  p <- ifelse(larger, waiting, partner[waiting])
  child <- ifelse(larger, partner[waiting], waiting)
  parent[child] <- p
  parent_overlap[child] <- partner_overlap[child]
  list(parent = parent, overlap = parent_overlap)
}

# The search with weights. A saving depends on which hyperedge of a pair is
# the child, so every pair is a candidate in both directions, and the first
# candidate between two unchecked hyperedges decides both roles.
.hg_bb_search_weighted <- function(p, child, overlap, saving, size, rank, m) {
  parent <- integer(m)
  parent_overlap <- integer(m)
  good <- saving > 0
  status <- rep(1L, m)
  status[tabulate(as.integer(p[good]), m) == 0L] <- 3L
  todo <- which(good)
  todo <- todo[.ho_order(-round(saving[todo], 5),
                         -(size[p[todo]] - size[child[todo]]),
                         rank[p[todo]], rank[child[todo]])]
  unchecked <- sum(status == 1L)
  for (k in todo) {
    if (unchecked == 0L) break
    e1 <- p[k]
    e2 <- child[k]
    if (status[e2] != 1L || status[e1] == 2L || status[e1] == 4L) next
    unchecked <- unchecked - if (status[e1] == 1L) 2L else 1L
    status[e1] <- 3L
    status[e2] <- 4L
    parent[e2] <- e1
    parent_overlap[e2] <- overlap[k]
  }
  list(parent = parent, overlap = parent_overlap)
}

# The backbone of the distinct, non-empty member lists `members` over `n`
# nodes. Returns the parent of every hyperedge (0 for a hyperedge of the
# backbone), its overlap with that parent, and the lengths in bits.
.hg_backbone_fit <- function(members, n, weight = NULL,
                             prior = "geometric", gamma = 1) {
  m <- length(members)
  size <- lengths(members)
  weight <- weight %||% rep(1, m)
  n_sizes <- length(unique(size))
  rank <- integer(m)
  rank[.ho_order(.hg_bb_keys(members, n))] <- seq_len(m)

  incidence <- Matrix::sparseMatrix(i = unlist(members),
                                    j = rep(seq_len(m), size),
                                    x = 1, dims = c(n, m))
  pairs <- Matrix::summary(Matrix::triu(Matrix::crossprod(incidence), k = 1L))
  a <- pairs$i
  b <- pairs$j
  overlap <- as.integer(round(pairs$x))

  mean_weight <- mean(weight)
  prior_mean <- c(parent = 1 + 2 * (mean_weight - 1) / (1 + gamma),
                  child = 1 + 2 * gamma * (mean_weight - 1) / (1 + gamma))
  weight_parent <- .hg_bb_weight_length(weight, prior_mean[["parent"]], prior)
  weight_child <- .hg_bb_weight_length(weight, prior_mean[["child"]], prior)
  alone <- .hg_bb_log(n_sizes) + lchoose(n, size) + weight_parent
  from_parent <- function(child, p, overlap) {
    .hg_bb_log(n_sizes) + .hg_bb_log(pmin(size[p], size[child])) +
      lchoose(size[p], overlap) + lchoose(n - size[p], size[child] - overlap) +
      weight_child[child]
  }

  weighted <- any(weight != 1)
  found <- if (weighted) {
    p <- c(a, b)
    child <- c(b, a)
    both <- c(overlap, overlap)
    .hg_bb_search_weighted(p, child, both,
                           alone[child] - from_parent(child, p, both),
                           size, rank, m)
  } else {
    earlier <- rank[a] < rank[b]
    first <- as.integer(ifelse(earlier, a, b))
    second <- as.integer(ifelse(earlier, b, a))
    .hg_bb_search(first, second, overlap,
                  alone[second] - from_parent(second, first, overlap),
                  size, rank, m)
  }

  length <- alone
  child <- which(found$parent > 0L)
  length[child] <- from_parent(child, found$parent[child], found$overlap[child])
  list(parent = found$parent, overlap = found$overlap,
       bits = length / log(2), alone = alone / log(2),
       n_sizes = n_sizes, weighted = weighted, mean_weight = mean_weight,
       prior_mean = prior_mean)
}

# A vector of counts as integers, or as it is when one of them is past the
# largest integer.
.hg_bb_count <- function(x) {
  if (all(x <= .Machine$integer.max)) as.integer(x) else as.numeric(x)
}

# The weight of every hyperedge of `hg` from the `edge_weights` argument, or
# NULL without weights. A weight is a count: the lengths of the weights lose
# their precision long before the largest double, so a weight past the
# largest integer is refused here, and so is a sum of copies past it in
# hg_backbone().
.hg_backbone_weights <- function(hg, edge_weights) {
  if (is.null(edge_weights)) return(NULL)
  m <- hg$n_hyperedges
  if (identical(edge_weights, "count")) {
    return(as.numeric(hg$window_counts %||% hg$edge_multiplicity %||%
                        rep(1, m)))
  }
  whole <- is.numeric(edge_weights) && !is.factor(edge_weights) &&
    length(edge_weights) == m && !anyNA(edge_weights) &&
    all(is.finite(edge_weights)) && all(edge_weights >= 1) &&
    all(edge_weights <= .Machine$integer.max) &&
    all(edge_weights == round(edge_weights))
  if (!whole) {
    .ho_input_error(sprintf(paste0(
      "`edge_weights` must be NULL, \"count\", or one whole number from 1 ",
      "to %d per hyperedge (%d)"), .Machine$integer.max, m))
  }
  as.numeric(edge_weights)
}

#' Backbone of a hypergraph by minimum description length
#'
#' Finds a set of hyperedges from which the other hyperedges of a
#' hypergraph can be described in few bits and returns it as a hypergraph,
#' the backbone. A hyperedge that shares most of its nodes with a hyperedge
#' of the backbone is left out when it takes fewer bits to describe it from
#' that hyperedge than to describe it on its own.
#'
#' The hypergraph is described in two parts. The hyperedges of the backbone,
#' the parents, are described one by one: a parent of size \eqn{|p|} among
#' \eqn{N} nodes takes
#' \deqn{H(p) = \log_2 L + \log_2 {N \choose |p|}}
#' bits, where \eqn{L} is the number of distinct hyperedge sizes. Every other
#' hyperedge, a child, is described from one parent that shares at least one
#' node with it. A child of size \eqn{|c|} that shares \eqn{o} nodes with its
#' parent takes
#' \deqn{H(c \mid p) = \log_2 L + \log_2 \min(|p|, |c|) +
#'   \log_2 {|p| \choose o} + \log_2 {N - |p| \choose |c| - o}}
#' bits. The description length of a backbone is the sum over all
#' hyperedges, and the backbone is chosen to make it small. A hyperedge is
#' a child only when that saves bits, that is, when
#' \eqn{H(c) - H(c \mid p)} is positive. The saving is large for a child
#' that lies almost entirely inside a parent with few nodes. It is small,
#' and can be negative, when the parent holds a large share of the nodes,
#' even for a child nested in it, because little is learned from knowing
#' that the child lies inside such a parent. No threshold or significance
#' level is set.
#'
#' The description length is computed on the distinct hyperedges. Hyperedges
#' with the same members count as one hyperedge, and a hyperedge without
#' members is left out. \eqn{N} is the number of nodes that belong to at
#' least one hyperedge.
#'
#' The shortest description cannot be found by trying every subset of a
#' large hypergraph. The search is greedy. Pairs of overlapping hyperedges
#' are taken from the largest saving down, and a pair is accepted when each
#' child keeps one parent and no parent becomes a child. Savings that agree
#' to five decimals of a nat count as equal. Equal savings are taken by the
#' sizes of the two hyperedges and then in the order of the node names, so
#' the result does not depend on the order of the hyperedges or of the
#' nodes in `hg`.
#'
#' The description found is short, and it is not guaranteed to be the
#' shortest. On small random hypergraphs, where every subset can be tried,
#' it was less than 2 percent longer than the shortest one on average and
#' up to 11 percent longer in single cases. Without weights it was the
#' shortest one in about two thirds of the cases. A compression of 1
#' therefore means that the search found no saving.
#'
#' A backbone is a summary of the overlap structure. A child is redundant
#' for this description only: it may still be a separate event, such as a
#' second meeting of the same group, and the backbone does not test whether
#' a hyperedge is more frequent than chance.
#'
#' @section Weights:
#' With `edge_weights`, a hyperedge that occurs often is more likely to stay
#' in the backbone. Each weight is described under a prior that depends on
#' the role of the hyperedge, with a larger mean for parents than for
#' children. `gamma` is the ratio of the two means after 1 is subtracted
#' from each, so a small `gamma` makes it expensive to describe a heavy
#' hyperedge as a child. At `gamma = 1` the two priors are equal, a weight
#' takes the same bits in either role, and the savings are those of the
#' unweighted description. The mean weight over both roles is the mean
#' weight of the hypergraph.
#'
#' A weight is a whole number of at least 1. A weight of 1 adds no bits in
#' either role. The weights of hyperedges with the same members are added,
#' and if every distinct hyperedge then has weight 1, the result is that of
#' the unweighted backbone.
#'
#' The search differs when a weight above 1 is present. The saving then
#' depends on which hyperedge of a pair is the child, and the first accepted
#' pair between two undecided hyperedges fixes both roles. A hyperedge that
#' saves no bits as the parent of any hyperedge it overlaps is kept in the
#' backbone. For these reasons the backbone at `gamma = 1` may differ from
#' the unweighted backbone.
#'
#' @param hg A `net_hg` hypergraph, such as one created by [hypergraph()].
#' @param edge_weights The weights of the hyperedges. `NULL` (default)
#'   gives the unweighted backbone. `"count"` weights each distinct
#'   hyperedge by the number of hyperedges in `hg` with its members, or by
#'   its window count in a hypergraph created by [hypergraph_window()]. A
#'   numeric vector gives one whole number of at least 1, and at most the
#'   largest integer, per hyperedge, in the order of the hyperedges of `hg`;
#'   the weights of hyperedges with the same members are added.
#' @param prior The distribution of the weights, `"geometric"` (default) or
#'   `"poisson"`. The geometric prior has the heavier tail, so it charges
#'   less for a few very large weights. Used only with `edge_weights`.
#' @param gamma The ratio of the prior mean weight of a child to that of a
#'   parent, each less 1: one number above 0 and at most 1 (default `0.5`).
#'   Smaller values keep more of the heavy hyperedges in the backbone. Used
#'   only with `edge_weights`.
#' @param drop_isolated If `TRUE` (default), a node that belongs to no
#'   hyperedge of the backbone is removed from it. If `FALSE`, the backbone
#'   keeps every node of `hg`.
#' @return A hypergraph of class `net_hg_backbone`: the backbone, a
#'   sub-hypergraph of `hg` with one hyperedge for each distinct parent.
#'   That hyperedge is the first hyperedge of `hg` with those members, with
#'   its membership weights unchanged, and its multiplicity is the number of
#'   hyperedges of `hg` with those members. The backbone keeps the classes
#'   of `hg` and is read and analyzed as `hg` is. Two further tables are
#'   read with [hg_get()].
#'
#'   `hg_get(x, what = "summary")` has one row with the columns
#'   \describe{
#'     \item{`n_hyperedges`}{The number of distinct hyperedges of `hg`.}
#'     \item{`n_backbone`}{The number of hyperedges in the backbone.}
#'     \item{`length`}{The description length with the backbone, in bits.}
#'     \item{`baseline`}{The description length when every hyperedge is
#'       described on its own, in bits.}
#'     \item{`compression`}{`length / baseline`, between 0 and 1. A value
#'       of 1 means that no hyperedge was described from another; lower
#'       values mean more redundancy among the hyperedges.}
#'   }
#'
#'   `hg_get(x, what = "roles")` has one row per distinct hyperedge of `hg`
#'   with the columns
#'   \describe{
#'     \item{`hyperedge`}{The name of the hyperedge.}
#'     \item{`size`}{Its number of nodes.}
#'     \item{`weight`}{Its weight, 1 without `edge_weights`.}
#'     \item{`role`}{`"parent"` for a hyperedge of the backbone, `"child"`
#'       otherwise.}
#'     \item{`parent`}{For a child, the hyperedge it is described from;
#'       `NA` for a parent.}
#'     \item{`overlap`}{For a child, the number of nodes it shares with its
#'       parent; `NA` for a parent.}
#'     \item{`bits`}{The bits the hyperedge takes in the description. The
#'       column sums to `length`.}
#'     \item{`saved`}{The bits saved by describing a child from its parent
#'       in place of describing it on its own; 0 for a parent.}
#'   }
#' @section Conditions:
#'   An error of class `hypergraphs_bad_input` is raised if `hg` is not a
#'   `net_hg`, if it has no hyperedge with a member, if `edge_weights` is
#'   not `NULL`, `"count"` or one whole number of at least 1 per hyperedge,
#'   if a weight, or the sum of the weights of hyperedges with the same
#'   members, is above the largest integer, if `prior` is not `"geometric"`
#'   or `"poisson"`, if `gamma` is not one number above 0 and at most 1, or
#'   if an argument of [hg_get()] does not apply to the requested table.
#'
#'   A warning of class `hypergraphs_undefined_statistic` is given, and
#'   `compression` is `NA`, when the baseline is 0 bits. This occurs when
#'   the only distinct hyperedge holds every node.
#' @seealso [hg_subset()] to keep hyperedges by name, size or attribute,
#'   [hg_null_test()] to test overlap against a null model, and
#'   [hg_measures()] for the size and overlap of the hyperedges.
#' @examples
#' # tribunals nested in, or nearly equal to, another tribunal are left out
#' tribunals <- hypergraph(icsid_tribunals, node = "arbitrator",
#'                         hyperedge = "case")
#' backbone <- hg_backbone(tribunals)
#' backbone
#' hg_get(backbone, what = "summary")
#'
#' # the hyperedges that were described most cheaply from another
#' hg_get(backbone, what = "roles", role = "child", sort_by = "saved",
#'        top = 5)
#'
#' # weights: a set of members that occurs often is kept
#' meetings <- data.frame(
#'   person = c("Ana", "Ben", "Cai", "Ana", "Ben", "Ana", "Ben",
#'              "Ana", "Ben", "Cai", "Dee", "Dee", "Eli"),
#'   meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3",
#'               "m4", "m4", "m5", "m5", "m6", "m6")
#' )
#' groups <- hypergraph(meetings, node = "person", hyperedge = "meeting")
#' plain <- hg_backbone(groups)
#' weighted <- hg_backbone(groups, edge_weights = "count", gamma = 0.1)
#' hg_get(plain, what = "roles")
#' hg_get(weighted, what = "roles")
#' @export
hg_backbone <- function(hg, edge_weights = NULL,
                        prior = c("geometric", "poisson"), gamma = 0.5,
                        drop_isolated = TRUE) {
  .thg_check_hg(hg)
  priors <- c("geometric", "poisson")
  if (!identical(prior, priors) &&
      !(is.character(prior) && length(prior) == 1L && prior %in% priors)) {
    .ho_input_error("`prior` must be \"geometric\" or \"poisson\"")
  }
  prior <- prior[[1L]]
  gamma <- .ho_check_number(gamma, "gamma", min = 0, max = 1)
  if (gamma == 0) .ho_input_error("`gamma` must be above 0 and at most 1")
  .ho_check_flag(drop_isolated, "drop_isolated")
  weight_in <- .hg_backbone_weights(hg, edge_weights)

  # the distinct hyperedges, each the first hyperedge of `hg` with its
  # members; the weights and the counts of the copies of one are added
  members <- .thg_edge_members(hg$incidence)
  signature <- vapply(members, paste, collapse = "\r", character(1L))
  copy_of <- match(signature, unique(signature))
  total <- function(x) as.numeric(rowsum(as.numeric(x), copy_of))
  first <- !duplicated(signature)
  members <- members[first]
  names <- (colnames(hg$incidence) %||%
              sprintf("h%d", seq_along(first)))[first]
  weight <- if (!is.null(weight_in)) total(weight_in)
  if (any(weight > .Machine$integer.max)) {
    .ho_input_error(sprintf(paste0(
      "the weights of hyperedges with the same members add up to more ",
      "than %d, the largest weight"), .Machine$integer.max))
  }
  copies <- total(hg$edge_multiplicity %||% rep(1, length(signature)))
  windows <- if (!is.null(hg$window_counts)) total(hg$window_counts)
  filled <- lengths(members) > 0L
  if (!any(filled)) {
    .ho_input_error("`hg` has no hyperedge with a member")
  }
  members <- members[filled]
  names <- names[filled]
  weight <- weight[filled]
  # the nodes are numbered in the order of their names, so that the order of
  # the keys, and with it every tie, is that of the names and not that of the
  # rows of the incidence matrix
  node_names <- rownames(hg$incidence) %||%
    as.character(seq_len(nrow(hg$incidence)))
  used <- unique(unlist(members))
  used <- used[.ho_order(node_names[used])]
  members <- lapply(members, function(nodes) .ho_sort(match(nodes, used)))

  fit <- .hg_backbone_fit(members, length(used), weight, prior, gamma)
  is_parent <- fit$parent == 0L
  roles <- data.frame(
    hyperedge = names,
    size = lengths(members),
    weight = weight %||% rep(1, length(members)),
    role = ifelse(is_parent, "parent", "child"),
    parent = ifelse(is_parent, NA_character_, names[pmax(fit$parent, 1L)]),
    overlap = ifelse(is_parent, NA_integer_, fit$overlap),
    bits = fit$bits,
    saved = ifelse(is_parent, 0, fit$alone - fit$bits),
    stringsAsFactors = FALSE
  )
  baseline <- sum(fit$alone)
  length <- sum(fit$bits)
  if (baseline == 0) {
    warning(warningCondition(paste0(
      "the hypergraph takes 0 bits to describe, so its compression is ",
      "undefined and is NA"),
      class = "hypergraphs_undefined_statistic", call = NULL))
  }
  summary <- data.frame(
    n_hyperedges = length(members),
    n_backbone = sum(is_parent),
    length = length,
    baseline = baseline,
    compression = if (baseline == 0) NA_real_ else length / baseline
  )

  # the backbone is a sub-hypergraph of `hg`: a parent keeps its members,
  # its membership weights and its attributes, and stands for every copy
  out <- hg_subset(hg, edges = names[is_parent],
                   drop_isolated = drop_isolated)
  out$edge_multiplicity <- .hg_bb_count(copies[filled][is_parent])
  if (!is.null(windows)) {
    out$window_counts <- .hg_bb_count(windows[filled][is_parent])
  }
  out$backbone <- list(
    roles = roles, summary = summary, weighted = fit$weighted,
    prior = prior, gamma = gamma, n_nodes = length(used),
    n_sizes = fit$n_sizes, mean_weight = fit$mean_weight,
    prior_mean = fit$prior_mean
  )
  class(out) <- c("net_hg_backbone", setdiff(class(out), "net_hg_backbone"))
  out
}

#' @rdname hg_backbone
#' @param x A `net_hg_backbone` object.
#' @param what The table to read. `"roles"` and `"summary"` are the tables
#'   of the backbone described under Value. Any other value, and `NULL`,
#'   reads the backbone as the hypergraph it is; see [hg_get.net_hg()].
#' @param ... For [hg_get()], further arguments of the hypergraph tables.
#'   Must be empty for `"roles"` and `"summary"`. Ignored by `print()`.
#' @param role For `what = "roles"`, keep the rows with this role,
#'   `"parent"` or `"child"`. `NULL` (default) keeps all rows.
#' @param sort_by For `what = "roles"`, order the rows from the largest
#'   value of this column down: `"saved"`, `"bits"`, `"size"`, `"weight"`
#'   or `"overlap"`. `NULL` (default) keeps the order of the hyperedges.
#' @param top For `what = "roles"`, keep the first `top` rows after
#'   filtering and ordering. `NULL` (default) keeps all rows.
#' @export
hg_get.net_hg_backbone <- function(x, what = NULL, ..., role = NULL,
                                   sort_by = NULL, top = NULL) {
  what <- unname(what)
  own <- is.character(what) && length(what) == 1L &&
    what %in% c("roles", "summary")
  if (!own) {
    if (!is.null(role)) {
      .ho_input_error("`role` applies only to `what = \"roles\"`")
    }
    return(NextMethod())
  }
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_backbone`")
  if (identical(what, "summary")) {
    if (!is.null(role) || !is.null(sort_by) || !is.null(top)) {
      .ho_input_error(
        "`role`, `sort_by` and `top` apply only to `what = \"roles\"`")
    }
    return(x$backbone$summary)
  }
  out <- x$backbone$roles
  if (!is.null(role)) {
    if (!is.character(role) || length(role) != 1L ||
        !role %in% c("parent", "child")) {
      .ho_input_error("`role` must be \"parent\" or \"child\"")
    }
    out <- out[out$role == role, , drop = FALSE]
  }
  if (!is.null(sort_by)) {
    columns <- c("saved", "bits", "size", "weight", "overlap")
    if (!is.character(sort_by) || length(sort_by) != 1L ||
        !sort_by %in% columns) {
      .ho_input_error(sprintf("`sort_by` must be one of %s",
                              paste(sprintf("\"%s\"", columns),
                                    collapse = ", ")))
    }
    out <- out[.ho_order(-out[[sort_by]], seq_len(nrow(out))), , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}

# The line that names a backbone: its share of the hyperedges, the
# compression and the two description lengths.
.hg_backbone_header <- function(x) {
  s <- x$backbone$summary
  sprintf(
    "Backbone: %d of %s, compression %s (%s of %s bits)%s\n",
    s$n_backbone, .ho_n(s$n_hyperedges, "hyperedge"),
    if (is.na(s$compression)) "NA" else sprintf("%.2f", s$compression),
    format(round(s$length, 1), big.mark = ",", nsmall = 1),
    format(round(s$baseline, 1), big.mark = ",", nsmall = 1),
    if (x$backbone$weighted) {
      sprintf("; weights with a %s prior, gamma = %s", x$backbone$prior,
              format(x$backbone$gamma))
    } else "")
}

#' @rdname hg_backbone
#' @param n The number of hyperedges to print.
#' @return For `print()`, `x`, invisibly.
#' @export
print.net_hg_backbone <- function(x, n = 10L, ...) {
  .ho_cat(.hg_backbone_header(x))
  NextMethod()
  invisible(x)
}

#' @rdname hg_backbone
#' @param object A `net_hg_backbone` object.
#' @return For `summary()`, the table of the nodes of the backbone and their
#'   degrees, invisibly, as for any hypergraph. The line on the backbone is
#'   printed above the summary of the hypergraph.
#' @export
summary.net_hg_backbone <- function(object, ...) {
  .ho_cat(.hg_backbone_header(object))
  NextMethod()
}
