# Degree-preserving null-model test for hypergraph structure. The null
# fixes both margins of the binary membership matrix (every vertex keeps its
# hyperdegree, every hyperedge its size) and randomizes which memberships
# occur, via checkerboard swaps (the bipartite swap null of Gotelli 2000).
# Observed structure beyond that null is structure the degree sequences
# alone cannot explain.

# One MCMC chain of checkerboard swap attempts on a binary matrix. An
# attempt draws two memberships (two occupied cells) uniformly at random
# and, when they lie in different rows and columns and the two crossed cells
# are empty, moves them to the crossed cells: [1,0;0,1] becomes [0,1;1,0].
# All row and column sums are kept exactly. The proposal is symmetric, so
# the chain is uniform over the matrices with these margins. Drawing
# occupied cells, not two rows and two columns, is what lets the chain move
# on a sparse matrix: two random rows and columns show a checkerboard with
# probability near 2 p^2 (1 - p)^2 at fill p, which is about zero for the
# fill of an ordinary hypergraph. A matrix more than half full is swapped
# on its complement, which has the same checkerboards.
.thg_swap_chain <- function(m, attempts) {
  dense <- 2 * sum(m) > length(m)
  if (dense) m <- 1L - m
  cells <- which(m == 1L, arr.ind = TRUE)
  n_cells <- nrow(cells)
  if (n_cells >= 2L && attempts > 0L) {
    rows <- cells[, 1L]
    cols <- cells[, 2L]
    first <- sample.int(n_cells, attempts, replace = TRUE)
    second <- sample.int(n_cells, attempts, replace = TRUE)
    # sequential MCMC: each accepted swap changes the state the next attempt
    # sees, so the loop cannot be vectorized; candidate cells are drawn in
    # one vectorized batch above
    for (i in seq_len(attempts)) {
      a <- first[i]; b <- second[i]
      r1 <- rows[a]; c1 <- cols[a]; r2 <- rows[b]; c2 <- cols[b]
      if (r1 == r2 || c1 == c2) next
      if (m[r1, c2] != 0L || m[r2, c1] != 0L) next
      m[r1, c1] <- 0L; m[r2, c2] <- 0L; m[r1, c2] <- 1L; m[r2, c1] <- 1L
      cols[a] <- c2; cols[b] <- c1
    }
  }
  if (dense) m <- 1L - m
  m
}

# One configuration-model draw: vertex stubs (one per membership) are
# matched uniformly at random to hyperedge slots (Chodrow 2020). Margins are
# preserved only up to collapse -- if a vertex's stubs land twice in the same
# hyperedge the repeat collapses, costing that vertex a degree and that
# hyperedge a slot -- which is exactly how this null differs from the swap
# null, where both margins are exact.
.thg_configuration_draw <- function(m) {
  stubs <- rep.int(seq_len(nrow(m)), rowSums(m))
  slots <- rep.int(seq_len(ncol(m)), colSums(m))
  out <- matrix(0L, nrow(m), ncol(m), dimnames = dimnames(m))
  # permute by position: sample() on a single stub (vertex index i > 1)
  # would draw from seq_len(i) and invent memberships. With two or more
  # stubs this consumes the RNG exactly as sample(stubs) does.
  out[cbind(stubs[sample.int(length(stubs))], slots)] <- 1L
  out
}

# The degree-ordered assignment of Coupette et al. (2024, footnote 7): nodes
# in decreasing degree each choose their hyperedges uniformly, without
# replacement, among the hyperedges that still have a free slot, so a node
# never repeats within a hyperedge and both margins hold exactly. A draw
# that strands a node without enough open hyperedges is redrawn.
.thg_assignment_draw <- function(m, max_attempts = 100L) {
  degree <- rowSums(m)
  capacity_all <- colSums(m)
  order_nodes <- .ho_order(-degree, seq_along(degree))
  for (attempt in seq_len(max_attempts)) {
    out <- matrix(0L, nrow(m), ncol(m), dimnames = dimnames(m))
    capacity <- capacity_all
    ok <- TRUE
    # sequential by construction: each node's choice depends on the slots
    # the previous nodes left open
    for (i in order_nodes) {
      k <- degree[i]
      if (k == 0) next
      open <- which(capacity > 0)
      if (length(open) < k) {
        ok <- FALSE
        break
      }
      chosen <- if (length(open) == 1L) open else
        open[sample.int(length(open), k)]
      out[i, chosen] <- 1L
      capacity[chosen] <- capacity[chosen] - 1
    }
    if (ok) return(out)
  }
  stop(errorCondition(
    "the degree-ordered assignment stranded a node in every attempt",
    class = "hypergraphs_no_converge", call = NULL
  ))
}

# Statistics on the binary membership, computed directly from sparse
# cross-products. The delegated path (rebuild the hypergraph, take
# hg_measures(what = "overlap")) materializes a table quadratic in the
# hyperedge count on EVERY null replicate and dominated the test's
# runtime (measured: 4.4 s per replicate on 165 x 4043; the direct path
# is ~50 ms). Numerical identity with the delegated path is asserted in
# tests/testthat/test-null.R.
.thg_null_statistics <- function(m, statistic) {
  m_sparse <- Matrix::Matrix(m, sparse = TRUE) * 1
  sizes <- as.numeric(Matrix::colSums(m_sparse))
  n_nodes <- nrow(m)
  n_edges <- ncol(m)
  # one key per hyperedge, equal for hyperedges with the same members
  set_key <- if (any(c("repeated_edges", "avg_jaccard") %in% statistic)) {
    vapply(.thg_edge_members(m_sparse), paste, character(1L),
           collapse = "\r")
  }
  vapply(statistic, \(s) {
    switch(s,
      # Hyperedges whose member set already occurred: m minus distinct sets.
      repeated_edges = n_edges - length(unique(set_key)),
      # Member pairs counted with multiplicity minus distinct co-occurring
      # pairs: how many collaborations repeat an earlier one.
      repeated_pairs = {
        co <- methods::as(Matrix::tcrossprod(m_sparse), "TsparseMatrix")
        distinct <- sum(co@i < co@j & co@x != 0)
        sum(choose(sizes, 2)) - distinct
      },
      pairwise_participation = {
        co <- methods::as(Matrix::tcrossprod(m_sparse), "TsparseMatrix")
        .hg_pairwise_participation(sum(co@i < co@j & co@x > 0), n_nodes)
      },
      # undefined (NaN) with fewer than two hyperedges: no pair to average
      # The mean is taken over the distinct member sets, each with its
      # number of copies: two copies of a set have Jaccard 1, and two
      # different sets count once per pair of their copies. The
      # cross-product of the distinct sets is far smaller than the one of
      # all hyperedges when sets repeat (7,350 hyperedges holding 37 sets:
      # 0.9 s per draw against 0.01 s), and it is the same sum when none
      # does.
      avg_jaccard = if (n_edges < 2L) NaN else {
        first <- !duplicated(set_key)
        copies <- as.numeric(tabulate(match(set_key, set_key[first])))
        set_sizes <- sizes[first]
        co <- methods::as(Matrix::crossprod(m_sparse[, first, drop = FALSE]),
                          "TsparseMatrix")
        keep <- co@i < co@j & co@x > 0
        inter <- co@x[keep]
        a <- co@i[keep] + 1L
        b <- co@j[keep] + 1L
        between <- sum(copies[a] * copies[b] * inter /
                         (set_sizes[a] + set_sizes[b] - inter))
        # copies of an empty hyperedge share nothing and score 0
        within <- sum(choose(copies[set_sizes > 0], 2))
        (between + within) / (n_edges * (n_edges - 1) / 2)
      },
      stop("unknown statistic: ", s)
    )
  }, numeric(1))
}

# A seed is NULL or one whole number in the integer range: set.seed() would
# truncate a fraction and fail with an unclassed error on anything else.
.thg_check_seed <- function(seed, arg = "seed") {
  if (!is.null(seed) &&
      !(is.numeric(seed) && !is.factor(seed) && length(seed) == 1L &&
          is.finite(seed) && abs(seed - round(seed)) < sqrt(.Machine$double.eps) &&
          abs(seed) <= .Machine$integer.max)) {
    .thg_bad_input(sprintf("`%s` must be NULL or one whole number", arg))
  }
  invisible(seed)
}

#' Degree-preserving null-model tests for hypergraphs
#'
#' Tests whether an observed structural statistic exceeds the value expected
#' under a null model based on the degree sequences of the hypergraph.
#'
#' The default null model preserves both margins of the binary incidence
#' matrix: every vertex retains its hyperdegree, and every hyperedge retains
#' its size. Memberships are randomized by a Markov chain Monte Carlo
#' (MCMC) procedure based on checkerboard swaps. Each swap attempt selects
#' two memberships at random and exchanges their hyperedges if neither
#' vertex is already a member of the other's hyperedge. The procedure
#' also makes moves when memberships are few, and it has a uniform
#' stationary distribution over hypergraphs with the specified margins. The burn-in consists of
#' `10 * nnz` swap attempts, with `nnz` attempts between successive samples,
#' where `nnz` is the number of memberships.
#'
#' All statistics are computed on the binarized hypergraph, as incidence
#' weights have no meaning under these null models. The statistic
#' `"pairwise_participation"` is the same as that reported by
#' `hg_measures(hg, what = "summary")`.
#'
#' Density and mean hyperedge size are not tested. Both are constant
#' under the swap and assignment null models, which preserve the number
#' of vertices, the number of hyperedges, and all hyperedge sizes. Under
#' the configuration null model, these statistics change only when
#' multiple memberships collapse into one. Use [hg_measures()] to
#' obtain their observed values.
#'
#' The permutation p-value is computed as `(1 + extreme) / (n + 1)`,
#' where `extreme` is the number of null statistics at least as extreme
#' as the observed statistic. By default, the test is two-sided, with
#' deviations measured from the null mean. The 2.5% and 97.5% quantiles
#' of the null distribution are reported in `null_lo` and `null_hi`,
#' respectively, to help assess the position of the observed statistic
#' within the null distribution.
#'
#' @param hg A `net_hg` hypergraph, such as one created by
#'   [text_hypergraph()] or [knn_hypergraph()].
#' @param statistic A character vector specifying one or more statistics
#'   to test:
#'   \describe{
#'     \item{`"pairwise_participation"`}{Pairwise participation.}
#'     \item{`"avg_jaccard"`}{Mean pairwise Jaccard similarity between
#'       hyperedges.}
#'     \item{`"repeated_edges"`}{Number of hyperedges whose member sets
#'       have already occurred.}
#'     \item{`"repeated_pairs"`}{Number of co-occurring vertex pairs
#'       counted with multiplicity minus the number of distinct
#'       co-occurring vertex pairs.}
#'   }
#' @param method A character string specifying the null model:
#'   \describe{
#'     \item{`"swap"`}{The default checkerboard swap model. Both margins
#'       are preserved exactly, and no vertex can occur more than once
#'       in a hyperedge.}
#'     \item{`"configuration"`}{The standard higher-order configuration
#'       model. Independent samples are generated by matching vertex
#'       stubs uniformly at random to hyperedge slots. Multiple stubs
#'       from the same vertex assigned to the same hyperedge collapse
#'       into a single membership, potentially reducing vertex degrees
#'       and hyperedge sizes.}
#'     \item{`"assignment"`}{A degree-ordered assignment model. Vertices
#'       are processed in decreasing order of degree, each selecting
#'       hyperedges without replacement from those with available slots.
#'       Both margins are preserved exactly, and no vertex occurs more
#'       than once in a hyperedge. However, the resulting samples are
#'       not uniformly distributed over the possible configurations.}
#'   }
#'   The swap model is more restrictive than the configuration model.
#'   The configuration model is useful for comparisons with results
#'   based on the standard higher-order configuration model.
#' @param n Number of null samples. A single whole number of at least
#'   19. Defaults to `199L`.
#' @param seed A single whole number used to seed the random number
#'   generator for reproducible null sampling, or `NULL` (the default)
#'   to use the current random number stream. The caller's random
#'   number stream is restored on exit.
#' @param alternative A character string specifying the alternative
#'   hypothesis: `"two_sided"` (the default), `"greater"`, or `"less"`.
#' @return A base `data.frame` with one row per requested statistic
#'   and columns `statistic`, `observed`, `null_mean`, `null_lo`,
#'   `null_hi`, `z`, `p_value`, `n`, and `method`.
#' @section Conditions:
#'   An error of class `hypergraphs_bad_input` is raised for invalid
#'   inputs, including an `n` that is not a single whole number of
#'   at least 19, a `seed` that is neither `NULL` nor a single whole
#'   number, and requests for `"density"` or `"avg_edge_size"`,
#'   regardless of the storage format of the incidence matrix.
#'
#'   The statistic `"avg_jaccard"` is undefined for hypergraphs with
#'   fewer than two hyperedges. Because the null models preserve the
#'   number of hyperedges, it is also undefined in every null sample.
#'   A warning of class `hypergraphs_undefined_statistic` is issued,
#'   and all columns in the corresponding result row contain `NA`
#'   except `statistic`, `n`, and `method`. Other requested statistics
#'   are tested as usual.
#'
#'   With `method = "configuration"`, a warning of class
#'   `hypergraphs_configuration_collapse` is issued if more than 1%
#'   of memberships collapse on average during stub matching. This
#'   occurs when hyperedges are large relative to the vertex set,
#'   as is typically the case in the document orientation.
#'
#'   Hypergraphs stored using a sparse incidence matrix (`sparse = TRUE`)
#'   raise an error of class `hypergraphs_sparse_unsupported`.
#' @examples
#' # do the same arbitrators sit together more often than tribunals of the
#' # same sizes, drawn from arbitrators with the same number of cases, would?
#' # The first 300 tribunals and 49 draws keep the example short.
#' seats <- head(icsid_tribunals, 900)
#' tribunals <- hypergraph(seats, node = "arbitrator", hyperedge = "case")
#' hg_null_test(tribunals, statistic = c("repeated_pairs", "repeated_edges"),
#'              n = 49, seed = 1)
#' @export
hg_null_test <- function(hg,
                         statistic = c("pairwise_participation", "avg_jaccard",
                                       "repeated_edges", "repeated_pairs"),
                         method = c("swap", "configuration", "assignment"),
                         n = 199L, seed = NULL,
                         alternative = c("two_sided", "greater", "less")) {
  .thg_check_hg(hg)
  fixed <- intersect(statistic, c("density", "avg_edge_size"))
  if (length(fixed) > 0L) {
    .thg_bad_input(sprintf(paste0(
      "%s cannot be tested: the swap and assignment nulls keep the vertex ",
      "count, the hyperedge count and the hyperedge sizes, and the ",
      "configuration null changes the sizes only when stub matching ",
      "collapses a membership; read it with hg_measures(hg, what = ",
      "\"summary\")"),
      paste0("`", fixed, "`", collapse = " and ")))
  }
  if (.thg_is_sparse(hg)) {
    stop(errorCondition(
      "the null test needs the dense representation for now",
      class = "hypergraphs_sparse_unsupported", call = NULL
    ))
  }
  # a statistic named twice is tested once
  statistic <- unique(match.arg(statistic, several.ok = TRUE))
  method <- match.arg(method)
  alternative <- match.arg(alternative)
  # one whole count, cast once: a fraction would draw floor(n) samples but
  # divide the p-value by the unrounded n
  n <- .ho_check_count(n, "n", min = 19)

  if (!is.null(seed)) {
    .thg_check_seed(seed)
    .ho_local_seed(seed)
  }

  membership <- (hg$incidence > 0) * 1L
  nnz <- sum(membership)
  observed <- .thg_null_statistics(membership, statistic)

  draws <- if (identical(method, "swap")) {
    state <- .thg_swap_chain(membership, attempts = 10L * nnz)
    vapply(seq_len(n), \(i) {
      state <<- .thg_swap_chain(state, attempts = nnz)
      .thg_null_statistics(state, statistic)
    }, numeric(length(statistic)))
  } else if (identical(method, "assignment")) {
    vapply(seq_len(n), \(i) {
      .thg_null_statistics(.thg_assignment_draw(membership), statistic)
    }, numeric(length(statistic)))
  } else {
    retained <- numeric(n)
    stats <- vapply(seq_len(n), \(i) {
      draw <- .thg_configuration_draw(membership)
      retained[i] <<- sum(draw)
      .thg_null_statistics(draw, statistic)
    }, numeric(length(statistic)))
    # Collapse is not a defect of the draw but it does weaken the null, and
    # it is severe whenever hyperedges are large relative to the vertex set
    # -- the usual case for document-orientation text hypergraphs. Surface it
    # rather than let the margins quietly shrink.
    # no membership, nothing to collapse (and no 0/0)
    lost <- if (nnz > 0) 1 - mean(retained) / nnz else 0
    if (lost > 0.01) {
      warning(warningCondition(
        sprintf(paste0("the configuration draws collapse %.1f%% of memberships ",
                       "on average, so vertex degrees and hyperedge sizes are ",
                       "preserved only approximately; method = \"swap\" preserves ",
                       "both margins exactly"), 100 * lost),
        class = "hypergraphs_configuration_collapse"
      ))
    }
    stats
  }
  draws <- matrix(draws, nrow = length(statistic))

  # A statistic the hypergraph cannot define (avg_jaccard with fewer than
  # two hyperedges) is undefined in every draw too, since all three nulls
  # keep the vertex and hyperedge counts: its row
  # is NA throughout, with a classed warning, and the other statistics are
  # still tested.
  undefined <- !is.finite(observed) |
    apply(draws, 1L, \(d) any(!is.finite(d)))
  if (any(undefined)) {
    warning(warningCondition(
      sprintf(paste0("%s undefined on this hypergraph (%d nodes, %d ",
                     "hyperedges); reported as NA"),
              paste0("`", statistic[undefined], "`", collapse = ", "),
              nrow(membership), ncol(membership)),
      class = "hypergraphs_undefined_statistic"
    ))
  }

  rows <- lapply(seq_along(statistic), \(i) {
    if (undefined[i]) {
      return(data.frame(
        statistic = statistic[i], observed = NA_real_, null_mean = NA_real_,
        null_lo = NA_real_, null_hi = NA_real_, z = NA_real_,
        p_value = NA_real_, n = n, method = method
      ))
    }
    null_draws <- draws[i, ]
    null_mean <- mean(null_draws)
    null_sd <- stats::sd(null_draws)
    centered_obs <- abs(observed[i] - null_mean)
    extreme <- switch(alternative,
      two_sided = sum(abs(null_draws - null_mean) >= centered_obs -
                        sqrt(.Machine$double.eps)),
      greater = sum(null_draws >= observed[i] - sqrt(.Machine$double.eps)),
      less = sum(null_draws <= observed[i] + sqrt(.Machine$double.eps))
    )
    data.frame(
      statistic = statistic[i],
      observed = unname(observed[i]),
      null_mean = null_mean,
      null_lo = unname(stats::quantile(null_draws, 0.025)),
      null_hi = unname(stats::quantile(null_draws, 0.975)),
      z = if (null_sd > 0) (observed[i] - null_mean) / null_sd else NA_real_,
      p_value = (1 + extreme) / (n + 1),
      n = n,
      method = method
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
