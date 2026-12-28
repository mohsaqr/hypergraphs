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

#' Minimum description length backbone of a hypergraph
#'
#' Extracts a subset of hyperedges that provides a compact description of a
#' hypergraph. The resulting hypergraph is called its backbone. A hyperedge
#' is omitted from the backbone when it can be described using fewer bits
#' relative to a retained hyperedge than on its own.
#'
#' The description consists of two parts. Hyperedges retained in the
#' backbone (parents) are described individually. Describing a parent of
#' size \eqn{|p|} among \eqn{N} nodes requires
#' \deqn{H(p) = \log_2 L + \log_2 {N \choose |p|}}
#' bits, where \eqn{L} is the number of distinct hyperedge sizes. Each
#' remaining hyperedge (child) is described relative to a single parent
#' with which it shares at least one node. Describing a child of size
#' \eqn{|c|} that shares \eqn{o} nodes with its parent requires
#' \deqn{H(c \mid p) = \log_2 L + \log_2 \min(|p|, |c|) +
#'   \log_2 {|p| \choose o} + \log_2 {N - |p| \choose |c| - o}}
#' bits.
#'
#' The objective is to minimize the total description length across all
#' hyperedges. A hyperedge can be assigned as a child only if doing so
#' reduces the description length, that is, if
#' \eqn{H(c) - H(c \mid p) > 0}. Savings are generally large when a child
#' shares nearly all its nodes with a relatively small parent. When a
#' parent contains a large proportion of all nodes, the savings may be
#' small or negative, even if the child is entirely contained within it.
#' This is because membership in a large parent provides relatively little
#' information about the child's members. No threshold or significance
#' level is required.
#'
#' Description lengths are computed using distinct hyperedges. Hyperedges
#' with identical membership are treated as a single hyperedge, and empty
#' hyperedges are excluded. Here, \eqn{N} is the number of nodes belonging
#' to at least one hyperedge.
#'
#' Because exhaustive search is impractical for large hypergraphs, a
#' greedy algorithm is used. Pairs of overlapping hyperedges are
#' considered in decreasing order of savings, subject to the constraints
#' that each child has only one parent and no parent is also a child.
#' Savings that agree to five decimal places when expressed in nats are
#' treated as ties. Ties are resolved by hyperedge sizes and then by node
#' names, making the result independent of the ordering of hyperedges and
#' nodes in `hg`.
#'
#' The greedy algorithm produces a compact description but does not
#' guarantee a global minimum. In small random hypergraphs for which
#' exhaustive search was feasible, the resulting description lengths were
#' less than 2 percent above the minimum on average and up to 11 percent
#' above it in individual cases. In the unweighted case, the algorithm
#' found the minimum in approximately two thirds of the cases. A
#' compression ratio of 1 therefore indicates that the algorithm found
#' no reduction in description length.
#'
#' The backbone summarizes the overlap structure of a hypergraph.
#' Classification as a child indicates redundancy in this description
#' only. A child may still represent a distinct event, such as a second
#' meeting of the same group. The method does not test whether hyperedges
#' occur more frequently than expected by chance.
#'
#' @section Weights:
#' When `edge_weights` is supplied, frequently occurring hyperedges are
#' more likely to be retained in the backbone. Hyperedge weights are
#' encoded using role-specific prior distributions, with a higher mean
#' for parents than for children. `gamma` specifies the ratio of the child
#' prior mean minus 1 to the parent prior mean minus 1. Smaller values
#' increase the cost of describing a heavily weighted hyperedge as a
#' child. At `gamma = 1`, the two priors are identical, so encoding a
#' weight costs the same for either role and the savings are identical
#' to those of the unweighted description. The mean weight across both
#' roles equals the mean hyperedge weight.
#'
#' Weights must be positive integers. A weight of 1 adds no bits for
#' either role. Weights of hyperedges with identical membership are
#' summed. If every distinct hyperedge has a weight of 1 after
#' aggregation, the result is identical to the unweighted backbone.
#'
#' The search algorithm differs when any weight exceeds 1. The savings
#' depend on which hyperedge in a pair is assigned as the child, and
#' accepting a pair of hyperedges whose roles have not yet been assigned
#' fixes both roles. A hyperedge that yields no savings as a parent of
#' any overlapping hyperedge is retained in the backbone. Consequently,
#' the weighted backbone at `gamma = 1` may differ from the unweighted
#' backbone.
#'
#' @param hg A `net_hg` hypergraph, such as one created by [hypergraph()].
#' @param edge_weights Hyperedge weights. `NULL` (default) computes an
#'   unweighted backbone. `"count"` weights each distinct hyperedge by
#'   the number of hyperedges in `hg` with identical membership, or by
#'   its window count if `hg` was created by [hypergraph_window()].
#'   Alternatively, a numeric vector supplies one positive integer per
#'   hyperedge, in the order of the hyperedges in `hg`. Each weight must
#'   not exceed the largest representable integer. Weights of hyperedges
#'   with identical membership are summed.
#' @param prior Prior distribution of the weights: `"geometric"` (default)
#'   or `"poisson"`. The geometric distribution has a heavier tail and
#'   assigns a lower description cost to a small number of very large
#'   weights. Used only when `edge_weights` is supplied.
#' @param gamma Ratio of the child prior mean minus 1 to the parent prior
#'   mean minus 1. A single number greater than 0 and no greater than 1
#'   (default `0.5`). Smaller values favor retaining heavily weighted
#'   hyperedges in the backbone. Used only when `edge_weights` is supplied.
#' @param drop_isolated Logical. If `TRUE` (default), nodes that do not
#'   belong to any backbone hyperedge are removed. If `FALSE`, all nodes
#'   of `hg` are retained.
#' @return A hypergraph of class `net_hg_backbone`, containing one
#'   hyperedge for each distinct parent. Each retained hyperedge is the
#'   first hyperedge in `hg` with that membership, with its membership
#'   weights unchanged. Its multiplicity is the number of hyperedges
#'   in `hg` with identical membership. The returned object retains the
#'   classes of `hg` and can be accessed and analyzed in the same way.
#'   Two additional tables are available through [hg_get()].
#'
#'   `hg_get(x, what = "summary")` returns a one-row table with the
#'   following columns:
#'   \describe{
#'     \item{`n_hyperedges`}{Number of distinct hyperedges in `hg`.}
#'     \item{`n_backbone`}{Number of hyperedges in the backbone.}
#'     \item{`length`}{Total description length using the backbone,
#'       in bits.}
#'     \item{`baseline`}{Total description length when each hyperedge
#'       is described individually, in bits.}
#'     \item{`compression`}{Ratio of `length` to `baseline`, between
#'       0 and 1. A value of 1 indicates that no hyperedge was described
#'       relative to another. Lower values indicate greater redundancy
#'       among hyperedges.}
#'   }
#'
#'   `hg_get(x, what = "roles")` returns one row per distinct hyperedge
#'   in `hg`, with the following columns:
#'   \describe{
#'     \item{`hyperedge`}{Hyperedge name.}
#'     \item{`size`}{Number of nodes in the hyperedge.}
#'     \item{`weight`}{Hyperedge weight, or 1 when `edge_weights` is
#'       `NULL`.}
#'     \item{`role`}{`"parent"` for a retained hyperedge or `"child"` for
#'       an omitted hyperedge.}
#'     \item{`parent`}{Name of the parent relative to which a child is
#'       described; `NA` for parents.}
#'     \item{`overlap`}{Number of nodes shared by a child and its parent;
#'       `NA` for parents.}
#'     \item{`bits`}{Description length of the hyperedge in bits.
#'       The sum of this column equals `length`.}
#'     \item{`saved`}{Reduction in description length, in bits, obtained
#'       by describing a child relative to its parent rather than
#'       individually; 0 for parents.}
#'   }
#' @section Conditions:
#' An error of class `hypergraphs_bad_input` is raised if:
#' \itemize{
#'   \item `hg` is not a `net_hg` object or contains no nonempty hyperedges.
#'   \item `edge_weights` is neither `NULL`, `"count"`, nor a vector
#'     containing one positive integer per hyperedge.
#'   \item An individual weight or the sum of weights for hyperedges with
#'     identical membership exceeds the largest representable integer.
#'   \item `prior` is neither `"geometric"` nor `"poisson"`.
#'   \item `gamma` is not a single number in the interval \eqn{(0, 1]}.
#'   \item An argument supplied to [hg_get()] does not apply to the
#'     requested table.
#' }
#'
#' A warning of class `hypergraphs_undefined_statistic` is issued and
#' `compression` is set to `NA` when the baseline description length is
#' zero. This occurs when the only distinct hyperedge contains every node.
#' @seealso [hg_subset()] for selecting hyperedges by name, size or
#'   attribute; [hg_null_test()] for testing overlap against a null model;
#'   and [hg_measures()] for measures of hyperedge size and overlap.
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
