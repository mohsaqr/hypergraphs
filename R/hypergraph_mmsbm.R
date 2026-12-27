# Hy-MMSBM: mixed-membership stochastic block model for hypergraphs
# (Ruggeri, Contisciani, Battiston & De Bacco 2023). Ported from the authors'
# reference implementation, github.com/nickruggeri/Hy-MMSBM (MIT),
# src/model/model.py: the EM updates `_w_update()` / `_u_update()`, the
# Poisson parameters `poisson_params()`, the log-likelihood and the
# initialisation `_init_w()` / `_init_u()`. Local oracle:
# local_testing_and_equivalence/test-oracle-mmsbm.R.
#
# Notation (paper, Eqs. 1-9): B is the binary incidence (nodes x hyperedges),
# A_e the hyperedge weight (multiplicity), u the N x K memberships, w the
# symmetric K x K affinity, s_e = sum_{i in e} u_i and
#   lambda_e = sum_{i<j in e} u_i' w u_j = (s_e' w s_e - sum_{i in e} u_i' w u_i) / 2
# (Appendix C, Eq. C2), which is linear in |e|: every sum below is exact for
# hyperedges of any size, so no size truncation is needed.

# Binary incidence pattern as a sparse dgCMatrix (nodes x hyperedges).
.mmsbm_pattern <- function(incidence) {
  pattern <- if (methods::is(incidence, "sparseMatrix")) {
    Matrix::drop0(incidence)
  } else {
    Matrix::Matrix(incidence != 0, sparse = TRUE)
  }
  pattern <- methods::as(methods::as(methods::as(pattern, "CsparseMatrix"),
                                     "generalMatrix"), "dMatrix")
  pattern@x <- rep(1, length(pattern@x))
  pattern
}

# lambda_e for every hyperedge (Eq. C2), plus the hyperedge sums s_e (E x K).
.mmsbm_lambda <- function(B, u, w) {
  s <- as.matrix(Matrix::crossprod(B, u))
  self_term <- as.numeric(Matrix::crossprod(B, rowSums((u %*% w) * u)))
  list(lambda = 0.5 * (rowSums((s %*% w) * s) - self_term), s = s)
}

# sum_{i<j in V} u_i' w u_j, over every node pair.
.mmsbm_pair_sum <- function(u, w) {
  u_sum <- colSums(u)
  0.5 * (sum((u_sum %*% w) * u_sum) - sum((u %*% w) * u))
}

# Log-likelihood, paper Eq. (5), up to additive constants free of (u, w):
#   -C sum_{i<j} u_i' w u_j + sum_e A_e log(lambda_e).
# With C = 1 this is the authors' HyMMSBM.log_likelihood().
.mmsbm_loglik <- function(B, A, u, w, C = 1) {
  lambda <- .mmsbm_lambda(B, u, w)$lambda
  -C * .mmsbm_pair_sum(u, w) + sum(A * log(lambda))
}

# EM / MAP update of w (Eq. 9 / A2, C absorbed into w as in model.py).
.mmsbm_w_update <- function(B, A, u, w, w_prior) {
  lp <- .mmsbm_lambda(B, u, w)
  multiplier <- A / lp$lambda
  first <- crossprod(lp$s, lp$s * multiplier)
  weighting <- as.numeric(B %*% multiplier)
  second <- crossprod(u, u * weighting)
  # both differences are sums over node pairs and cannot be negative; in
  # floating point they cancel to a small negative number, which would give
  # a negative affinity
  numerator <- 0.5 * w * pmax(first - second, 0)
  u_sum <- colSums(u)
  denominator <- 0.5 * pmax(outer(u_sum, u_sum) - crossprod(u), 0)
  updated <- numerator / (denominator + w_prior)
  updated[numerator == 0] <- 0
  updated
}

# EM / MAP update of u (Eq. 8 / A1, C absorbed into w as in model.py).
.mmsbm_u_update <- function(B, A, u, w, u_prior) {
  lp <- .mmsbm_lambda(B, u, w)
  multiplier <- A / lp$lambda
  first <- as.matrix(B %*% (lp$s * multiplier))
  weighting_sum <- as.numeric(B %*% multiplier)
  # as in the update of w: differences that cannot be negative are kept at 0
  numerator <- u * (pmax(first - weighting_sum * u, 0) %*% w)
  denominator <- pmax(matrix(as.numeric(w %*% colSums(u)), nrow(u), ncol(u),
                             byrow = TRUE) - u %*% w, 0)
  updated <- numerator / (denominator + u_prior)
  updated[numerator == 0] <- 0
  updated
}

# Random initialisation, as model.py `_init_w()` then `_init_u()`: w from
# Exp(w_prior) (uniform when the prior is 0), symmetrised from its upper
# triangle and diagonal when assortative; u from Exp(u_prior) (uniform when 0).
.mmsbm_init <- function(n, k, assortative, u_prior, w_prior) {
  draw_w <- if (w_prior == 0) stats::runif(k * k) else stats::rexp(k * k, w_prior)
  w <- matrix(draw_w, k, k)
  w[lower.tri(w)] <- t(w)[lower.tri(w)]
  if (assortative) w <- diag(diag(w), k, k)
  draw_u <- if (u_prior == 0) stats::runif(n * k) else stats::rexp(n * k, u_prior)
  list(u = matrix(draw_u, n, k), w = w)
}

# Has the fit stopped moving between two consecutive steps?
# "parameters" is HyMMSBM.fit()'s rule: ||w - w_old||_F / K < tol and
# ||u - u_old||_F / N < tol. It is not invariant to the rescaling
# u -> c u, w -> w / c^2 that leaves the likelihood unchanged, and under the
# default w prior (with no u prior) the MAP objective keeps gaining by
# shrinking w and growing u, so the rule never fires there.
# "membership" compares the row-normalised memberships instead (largest
# absolute change), which that rescaling leaves unchanged. A node whose
# membership became undefined (collapsed) or defined since the last check
# has moved, so the fit has not settled; nodes undefined at both checks
# (isolates, or rows collapsed earlier) do not block convergence, but a fit
# with no defined membership at all has nothing to settle and never does.
.mmsbm_settled <- function(u, w, old_u, old_w, tol, criterion) {
  if (criterion == "parameters") {
    return(sqrt(sum((w - old_w)^2)) / ncol(u) < tol &&
             sqrt(sum((u - old_u)^2)) / nrow(u) < tol)
  }
  share <- .mmsbm_share(u)
  old_share <- .mmsbm_share(old_u)
  defined <- rowSums(!is.finite(share)) == 0L
  if (!identical(defined, rowSums(!is.finite(old_share)) == 0L) ||
      !any(defined)) {
    return(FALSE)
  }
  change <- abs(share[defined, , drop = FALSE] -
                  old_share[defined, , drop = FALSE])
  max(change) < tol
}

# One EM run from (u, w), as HyMMSBM.fit(): w is updated before u in every
# step; with a tolerance, the change between consecutive steps is checked
# every `check_every` steps (0-based step index divisible by it, not the
# first) with .mmsbm_settled(). At the end C is removed from w (or from u,
# as sqrt(C), when w is fixed).
.mmsbm_em <- function(B, A, u, w, max_iter, tol, check_every, u_prior,
                      w_prior, C, criterion = "membership", fixed_u = FALSE,
                      fixed_w = FALSE) {
  old_u <- u
  old_w <- w
  converged <- FALSE
  finite <- TRUE
  iterations <- 0L
  # EM is a fixed-point iteration: step t starts from the parameters of step
  # t - 1 and may stop early, so the steps cannot be vectorised.
  for (it in seq_len(max_iter) - 1L) {
    if (!fixed_w) w <- .mmsbm_w_update(B, A, u, w, w_prior)
    if (!fixed_u) u <- .mmsbm_u_update(B, A, u, w, u_prior)
    iterations <- it + 1L
    if (!all(is.finite(u)) || !all(is.finite(w))) {
      finite <- FALSE
      break
    }
    if (!is.null(tol) && it %% check_every == 0L && it > 0L &&
        .mmsbm_settled(u, w, old_u, old_w, tol, criterion)) {
      converged <- TRUE
      break
    }
    old_u <- u
    old_w <- w
  }
  if (!fixed_w) {
    w <- w / C
  } else if (!fixed_u) {
    u <- u / sqrt(C)
  }
  list(u = u, w = w, iterations = iterations, converged = converged,
       finite = finite,
       loglik = if (finite) .mmsbm_loglik(B, A, u, w, C) else NA_real_)
}

# Validate a single number against a predicate, raising hypergraphs_bad_input.
.mmsbm_check_number <- function(x, arg, ok, what) {
  if (!(is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x) &&
        isTRUE(ok(x)))) {
    .thg_bad_input(sprintf("`%s` must be %s", arg, what))
  }
  invisible(x)
}

.mmsbm_whole <- function(x) isTRUE(all.equal(x, round(x)))

#' Mixed-membership community detection in hypergraphs (Hy-MMSBM)
#'
#' Fits a hypergraph mixed-membership stochastic block model (Hy-MMSBM).
#' Each node is assigned a vector of memberships in `k` communities, estimated
#' from a likelihood model of the entire hypergraph.
#'
#' The weight \eqn{A_e} of a hyperedge \eqn{e} follows a Poisson distribution
#' with mean \eqn{\lambda_e / \kappa_{|e|}}, where
#' \deqn{\lambda_e = \sum_{i < j \in e} u_i^\top w\, u_j,}
#' \eqn{u} is the non-negative \eqn{N \times k} membership matrix, \eqn{w}
#' is the symmetric, non-negative \eqn{k \times k} community affinity matrix,
#' and \eqn{\kappa_n = \frac{n(n-1)}{2}\binom{N-2}{n-2}} normalizes the
#' contribution of a hyperedge of size \eqn{n}. Here, \eqn{N} is the number
#' of nodes and \eqn{D} is the maximum hyperedge size.
#'
#' Summing over all possible hyperedges of sizes 2 through \eqn{D} gives
#' the normalization constant
#' \eqn{C = \sum_{n=2}^{D} 2 / (n(n-1)) = 2(1 - 1/D)}.
#' The resulting log-likelihood, up to additive constants independent of
#' \eqn{u} and \eqn{w}, is
#' \deqn{\mathcal{L} = -C \sum_{i<j} u_i^\top w\, u_j + \sum_e A_e \log \lambda_e.}
#'
#' The model is fitted by expectation-maximization (EM), with optional
#' exponential priors on the model parameters. The algorithm is ported from
#' the original implementation. Each iteration updates \eqn{w} followed by
#' \eqn{u}. The constant \eqn{C} is absorbed into \eqn{w} during fitting and
#' divided out before returning the fitted parameters.
#'
#' The calculations use the identity
#' \deqn{\lambda_e = (s_e^\top w s_e - \sum_{i\in e} u_i^\top w u_i)/2,}
#' where \eqn{s_e = \sum_{i \in e} u_i}, together with sparse matrix products
#' involving the incidence matrix. Each iteration therefore has computational
#' complexity \eqn{O(\mathrm{nnz}\,k + E k^2)}, where \eqn{\mathrm{nnz}} is
#' the number of non-zero incidence entries and \eqn{E} is the number of
#' hyperedges. Hyperedges of any size are handled exactly, including those
#' representing words that occur in every document.
#'
#' Because EM is only guaranteed to find a local optimum, the model is fitted
#' from `nstart` random starting points. The fit with the highest
#' log-likelihood is retained. The restarts table helps assess solution
#' stability by reporting the log-likelihood, number of iterations,
#' convergence status and adjusted Rand index of each start relative to
#' the hard partition of the retained fit.
#'
#' Hyperedges of size one contain no node pairs and have
#' \eqn{\lambda_e = 0}. They are therefore excluded from the model and
#' counted separately. Larger hyperedges can optionally be excluded using
#' `max_size`; by default, all hyperedges of size two or more are included.
#'
#' Nodes that belong to no retained hyperedge have \eqn{u_i = 0} after the
#' first EM iteration. Their memberships are reported as `NA`, and a
#' `hypergraphs_isolated_nodes` warning is issued.
#'
#' Nodes belonging to retained hyperedges may also have their membership
#' weights reduced to zero, or to subnormal values, by the multiplicative
#' EM updates. If the sum of a row of \eqn{u} falls below the numerical
#' precision of the largest row total, its memberships are reported as
#' `NA` rather than normalizing numerical remnants into apparently valid
#' memberships. Such nodes are reported with a
#' `hypergraphs_collapsed_membership` warning.
#'
#' Membership collapse is a property of the model rather than a failure
#' of the fitting algorithm. Because \eqn{\lambda_e} is a sum over node
#' pairs, a hyperedge containing three or more nodes can be explained
#' entirely by pairs that exclude a particular node \eqn{i}. Setting
#' \eqn{u_i = 0} can therefore leave the hyperedge's likelihood contribution
#' unchanged while removing the node's contribution to the penalty term
#' \eqn{-C \sum_{i<j} u_i^\top w\, u_j}.
#'
#' Membership collapse can be common in document hypergraphs, where word
#' hyperedges are predominantly of size three or more. For example, in a
#' legal corpus of 6,630 documents, approximately one third of the documents
#' have collapsed memberships when fitted with `k = 3`, both with and
#' without stop words and with `max_size = 25`. To estimate topic mixtures
#' for every document in a corpus, use [hg_topics()] instead.
#'
#' The membership of node \eqn{i} in community \eqn{k} is calculated as
#' \eqn{u_{ik} / \sum_q u_{iq}}. The hard community assignment is the
#' community with the largest membership. The magnitude of \eqn{u_i}
#' reflects the activity of the node, whereas its direction determines
#' its relative community memberships. At a likelihood maximum, many
#' membership values are close to or exactly zero or one; intermediate
#' values indicate mixed membership.
#'
#' Communities are numbered in decreasing order of total membership.
#' For a [text_hypergraph()] in which documents are nodes, communities
#' represent topics and memberships represent document-level topic
#' proportions.
#'
#' @param hg An object of class `net_hg`, as returned by
#'   [text_hypergraph()], [hypergraph_membership()], [hypergraph_window()]
#'   or another hypergraph constructor.
#' @param k Number of communities. A whole number between 1 and the number
#'   of nodes, inclusive.
#' @param assortative Logical. If `TRUE`, restrict the affinity matrix `w`
#'   to be diagonal, allowing only within-community interactions. If `FALSE`
#'   (the default), estimate the full affinity matrix.
#' @param nstart Number of random starts. Defaults to `10L`. Corresponds
#'   to the `--training_rounds` option in the original implementation.
#' @param max_iter Maximum number of EM iterations per start. Defaults to
#'   `5000L`.
#' @param tol Convergence tolerance. Defaults to `1e-5`. The change between
#'   two consecutive iterations is evaluated against this tolerance every
#'   `check_every` iterations. A start that reaches `max_iter` before
#'   satisfying the convergence criterion is reported as not converged.
#'   If the retained fit has not converged, a `hypergraphs_no_converge`
#'   warning is issued.
#' @param check_every Number of iterations between convergence checks.
#'   Defaults to `10L`, as in the original implementation.
#' @param criterion Convergence criterion. If `"membership"` (the default),
#'   use the largest absolute change in any membership. If `"parameters"`,
#'   use the Frobenius norm of the change in each parameter matrix, divided
#'   by `k` for `w` and by the number of nodes for `u`.
#'
#'   The likelihood is invariant to multiplying `u` by a constant \eqn{c}
#'   and dividing `w` by \eqn{c^2}. With the default `w_prior` and no
#'   `u_prior`, the parameters keep drifting along this scaling
#'   direction (`w` decreases and `u` increases), even after the memberships
#'   and log-likelihood have stabilized. Consequently, the `"parameters"`
#'   criterion is rarely satisfied under these settings.
#' @param w_prior,u_prior Rates of the exponential priors on `w` and `u`,
#'   respectively, for maximum a posteriori (MAP) estimation. A rate of
#'   `0` disables the corresponding prior; setting both rates to `0`
#'   gives maximum likelihood estimation. The defaults, `w_prior = 1`
#'   and `u_prior = 0`, follow the half-Bayesian specification intended
#'   to fix the scale of the parameters. The prior on `w` is applied to
#'   \eqn{C w}, the parameterization used during fitting.
#' @param max_size Maximum size of the hyperedges to include in the model.
#'   Corresponds to the `--max_hye_size` option in the original
#'   implementation. This value also defines \eqn{D} in the normalization
#'   constant \eqn{C}. If `NULL` (the default), no upper size limit is
#'   imposed and \eqn{D} is the largest hyperedge size in the data.
#' @param edge_weights `NULL` or positive hyperedge weights \eqn{A_e}.
#'   Supply one weight per hyperedge or a single weight to be recycled.
#'   If `NULL`, use the window counts for a [hypergraph_window()] object
#'   and unit weights otherwise. The incidence matrix is treated as
#'   binary; stored incidence weights, such as word counts or tf-idf
#'   values, are not used in the model.
#' @param seed `NULL` (the default) to use the current random number
#'   stream, or a whole number specifying the seed for the random starts.
#'   When a seed is supplied, the caller's random number stream is restored
#'   on exit.
#' @param parallel Logical. If `TRUE`, fit the `nstart` random starts in
#'   parallel using `parallel::mclapply()`. On Windows, the starts are
#'   fitted serially. Defaults to `FALSE`. All starting values are
#'   generated in order from a single random number stream before fitting,
#'   so parallel and serial execution give the same result.
#' @param n_cores Integer. Number of cores to use when `parallel = TRUE`.
#'   Defaults to `2`.
#' @return An object of class `net_hg_mmsbm`, stored as a list.
#'   Tables can be extracted using [hg_get()] with the following values
#'   of `what`:
#'   * `"membership"` (default): one row per node and community, with
#'     columns `node`, `community`, `membership` (normalized membership,
#'     summing to one across communities for each node with defined
#'     memberships) and `membership_weight` (the fitted, unnormalized
#'     membership parameter \eqn{u}).
#'   * `"nodes"`: one row per node, with columns `node`, `community`
#'     (the community with the largest membership) and `membership`
#'     (the corresponding membership value).
#'   * `"affinity"`: one row per community pair with `from <= to`, with
#'     columns `from`, `to` and `affinity` (the fitted affinity
#'     parameter \eqn{w}).
#'   * `"restarts"`: one row per random start, with columns `run`,
#'     `log_likelihood`, `iterations`, `converged`, `best` and
#'     `ari_to_best` (the adjusted Rand index comparing the hard
#'     partition of that start with the retained partition).
#'
#'   The `print()` method displays the model fit. The `summary()` method
#'   returns one row per community, with columns `community`, `size`
#'   (number of hard-assigned nodes), `mass` (total membership),
#'   `mean_membership` (mean membership among hard-assigned nodes) and
#'   `w_within` (within-community affinity). The `plot()` method
#'   visualizes the memberships, community affinities or random starts.
#'
#'   A `hypergraphs_bad_input` error is raised if `hg` is not a
#'   hypergraph, an argument is invalid, or no hyperedge of size two
#'   or more remains.
#' @seealso [hg_membership()] for soft memberships derived from a hard
#'   spectral partition.
#' @examples
#' hg <- text_hypergraph(c(
#'   cooking_1 = "simmer the soup with onions and carrots and salt",
#'   cooking_2 = "this soup recipe needs onions, carrots and salt",
#'   cooking_3 = "carrots and onions make a sweet soup",
#'   space_1 = "the telescope revealed a distant galaxy and stars",
#'   space_2 = "astronomers aimed the telescope at the stars",
#'   space_3 = "a distant galaxy full of stars",
#'   both = "astronomers eat soup with carrots under the stars"
#' ), stop_words = c("the", "with", "and", "a", "this", "at", "of", "under"))
#' fit <- hg_mmsbm(hg, k = 2, seed = 1)
#' fit
#' hg_get(fit, what = "nodes")
#' hg_get(fit, what = "restarts")
#' @export
hg_mmsbm <- function(hg, k, assortative = FALSE, nstart = 10L,
                     max_iter = 5000L, tol = 1e-5, check_every = 10L,
                     criterion = c("membership", "parameters"),
                     w_prior = 1, u_prior = 0, max_size = NULL,
                     edge_weights = NULL, seed = NULL, parallel = FALSE,
                     n_cores = 2L) {
  .thg_check_hg(hg)
  criterion <- match.arg(criterion)
  n <- hg$n_nodes
  whole <- function(lo, hi = Inf) \(x) .mmsbm_whole(x) && x >= lo && x <= hi
  .mmsbm_check_number(k, "k", whole(1, n),
                      sprintf("a whole number between 1 and %d (the nodes)", n))
  .mmsbm_check_number(nstart, "nstart", whole(1), "a whole number >= 1")
  .mmsbm_check_number(max_iter, "max_iter", whole(1), "a whole number >= 1")
  .mmsbm_check_number(check_every, "check_every", whole(1),
                      "a whole number >= 1")
  .mmsbm_check_number(tol, "tol", \(x) x > 0, "a positive number")
  .mmsbm_check_number(w_prior, "w_prior", \(x) x >= 0, "a number >= 0")
  .mmsbm_check_number(u_prior, "u_prior", \(x) x >= 0, "a number >= 0")
  if (!is.null(max_size)) {
    .mmsbm_check_number(max_size, "max_size", whole(2),
                        "NULL or a whole number >= 2")
  }
  if (!is.null(seed)) {
    .mmsbm_check_number(seed, "seed", .mmsbm_whole, "NULL or a whole number")
  }
  if (!(is.logical(assortative) && length(assortative) == 1L &&
        !is.na(assortative))) {
    .thg_bad_input("`assortative` must be TRUE or FALSE")
  }
  k <- as.integer(k)

  B_all <- .mmsbm_pattern(hg$incidence)
  m <- ncol(B_all)
  A_all <- edge_weights %||% hg$window_counts %||% rep(1, m)
  if (!(is.numeric(A_all) && length(A_all) %in% c(1L, m) &&
        all(is.finite(A_all)) && all(A_all > 0))) {
    .thg_bad_input(sprintf(
      "`edge_weights` must be positive numbers, one or one per hyperedge (%d)", m))
  }
  A_all <- rep_len(as.numeric(A_all), m)

  sizes <- Matrix::colSums(B_all)
  singleton <- sizes < 2
  oversize <- !singleton & !is.null(max_size) & sizes > (max_size %||% Inf)
  keep <- !singleton & !oversize
  if (!any(keep)) {
    .thg_bad_input("the hypergraph has no hyperedge of size 2 or more to fit")
  }
  B <- B_all[, keep, drop = FALSE]
  A <- A_all[keep]
  D <- as.integer(max_size %||% max(sizes[keep]))
  C <- 2 * (1 - 1 / D)
  nodes <- rownames(hg$incidence) %||% hg$nodes
  isolated <- Matrix::rowSums(B) == 0

  if (!is.null(seed)) .ho_local_seed(seed)
  # Starts drawn serially, one after the other, from one stream. EM itself
  # draws nothing, so every start is drawn before any is fitted and the fits
  # can run in parallel with the same result as the serial run.
  inits <- lapply(seq_len(nstart), \(start) {
    .mmsbm_init(n, k, assortative, u_prior, w_prior)
  })
  fits <- .ho_apply(inits, \(init) {
    .mmsbm_em(B, A, init$u, init$w, max_iter = as.integer(max_iter), tol = tol,
              check_every = as.integer(check_every), u_prior = u_prior,
              w_prior = w_prior, C = C, criterion = criterion)
  }, parallel = parallel, n_cores = n_cores)
  finite <- vapply(fits, \(f) f$finite, logical(1L))
  if (!any(finite)) {
    stop(errorCondition(
      "every Hy-MMSBM start produced non-finite parameters",
      class = "hypergraphs_no_converge", call = NULL))
  }
  if (!all(finite)) {
    warning(warningCondition(sprintf(
      "%d of %d Hy-MMSBM starts produced non-finite parameters and were discarded",
      sum(!finite), nstart), class = "hypergraphs_no_converge", call = NULL))
  }
  loglik <- vapply(fits, \(f) f$loglik, numeric(1L))
  best <- which.max(replace(loglik, !finite, -Inf))
  fit <- fits[[best]]
  converged <- vapply(fits, \(f) f$converged, logical(1L))
  if (!converged[best]) {
    warning(warningCondition(sprintf(
      "the kept Hy-MMSBM start did not converge in %d steps (tol = %g)",
      as.integer(max_iter), tol), class = "hypergraphs_no_converge", call = NULL))
  }

  # Communities numbered by decreasing total membership (ties: fitted order).
  share <- .mmsbm_share(fit$u)
  mass <- colSums(share, na.rm = TRUE)
  ord <- .ho_order(-mass, seq_len(k))
  labels <- paste("Community", seq_len(k))
  u <- fit$u[, ord, drop = FALSE]
  w <- fit$w[ord, ord, drop = FALSE]
  share <- share[, ord, drop = FALSE]
  dimnames(u) <- dimnames(share) <- list(nodes, labels)
  dimnames(w) <- list(labels, labels)

  hard_of <- \(f) .mmsbm_hard(.mmsbm_share(f$u))
  best_hard <- hard_of(fit)
  ari <- vapply(seq_len(nstart), \(j) {
    if (!finite[j]) return(NA_real_)
    .thg_ari(best_hard[!isolated], hard_of(fits[[j]])[!isolated])
  }, numeric(1L))

  if (any(isolated)) {
    warning(warningCondition(sprintf(
      "%d node(s) belong to no hyperedge of size 2 or more and have no membership (NA): %s",
      sum(isolated), paste(utils::head(nodes[isolated], 5L), collapse = ", ")),
      class = "hypergraphs_isolated_nodes", call = NULL))
  }
  collapsed <- !isolated & rowSums(is.na(share)) > 0L
  if (any(collapsed)) {
    warning(warningCondition(sprintf(paste0(
      "%d node(s) lie in fitted hyperedges but their memberships collapsed ",
      "to zero under EM (no membership, NA): %s. Hy-MMSBM sums a ",
      "hyperedge's rate over its node pairs, so in hyperedges of three or ",
      "more nodes the other members can explain it without these nodes; ",
      "for document mixtures in a text hypergraph use hg_topics()."),
      sum(collapsed), paste(utils::head(nodes[collapsed], 5L), collapse = ", ")),
      class = "hypergraphs_collapsed_membership", call = NULL))
  }
  # subnormal affinities and memberships are zero to working precision
  w[abs(w) < .Machine$double.xmin] <- 0
  u[abs(u) < .Machine$double.xmin] <- 0

  structure(list(
    u = u, w = w, membership = share, loglik = fit$loglik, k = k,
    restarts = data.frame(run = seq_len(nstart), log_likelihood = loglik,
                          iterations = vapply(fits, \(f) f$iterations,
                                              integer(1L)),
                          converged = converged,
                          best = seq_len(nstart) == best, ari_to_best = ari),
    n_nodes = n, n_hyperedges = sum(keep),
    dropped = c(singleton = sum(singleton), oversize = sum(oversize)),
    isolated = nodes[isolated], collapsed = nodes[collapsed],
    max_size = D, C = C,
    params = list(assortative = assortative, nstart = as.integer(nstart),
                  max_iter = as.integer(max_iter), tol = tol,
                  check_every = as.integer(check_every),
                  criterion = criterion, w_prior = w_prior,
                  u_prior = u_prior, max_size = max_size, seed = seed)
  ), class = "net_hg_mmsbm")
}

# Row-normalised memberships; NA for a node whose u is all zero.
.mmsbm_share <- function(u) {
  total <- rowSums(u)
  out <- u / total
  # A row whose total is below the precision of the largest row has
  # collapsed (EM's multiplicative updates drove it to zero or to subnormal
  # remnants); dividing the remnants would report arbitrary exact fractions
  # (1/3, 1/2, ...) as if they were mixtures. It has no membership.
  collapsed <- total <= .Machine$double.eps * max(total, 0)
  out[collapsed, ] <- NA_real_
  out
}

# Column of the largest membership of every node; NA for a node with none.
.mmsbm_hard <- function(share) {
  vapply(seq_len(nrow(share)), \(i) {
    if (anyNA(share[i, ])) NA_integer_ else which.max(share[i, ])
  }, integer(1L))
}

# The hard community table, one row per node.
.mmsbm_nodes <- function(x) {
  share <- x$membership
  top <- .mmsbm_hard(share)
  data.frame(
    node = rownames(share),
    community = colnames(share)[top],
    membership = share[cbind(seq_len(nrow(share)), top)],
    stringsAsFactors = FALSE
  )
}

#' @rdname hg_mmsbm
#' @param x An object of class `net_hg_mmsbm`.
#' @param what Character string specifying the table to return.
#'   See the Value section for available tables.
#' @param top Number of rows to return, starting from the first row.
#'   If `NULL` (the default), return all rows.
#' @param ... Additional arguments. Must be empty for [hg_get()];
#'   unrecognized arguments raise a `hypergraphs_bad_input` error.
#'   Ignored by the other methods documented on this page.
#' @export
hg_get.net_hg_mmsbm <- function(x, what = c("membership", "nodes",
                                            "affinity", "restarts"), ...,
                                top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_mmsbm`")
  what <- .ho_match_what(what)
  out <- switch(what,
    membership = data.frame(
      node = rep(rownames(x$u), times = x$k),
      community = rep(colnames(x$u), each = nrow(x$u)),
      membership = as.numeric(x$membership),
      membership_weight = as.numeric(x$u),
      stringsAsFactors = FALSE
    )[.ho_order(rep(seq_len(nrow(x$u)), times = x$k),
            rep(seq_len(x$k), each = nrow(x$u))), , drop = FALSE],
    nodes = .mmsbm_nodes(x),
    affinity = {
      pairs <- which(upper.tri(x$w, diag = TRUE), arr.ind = TRUE)
      pairs <- pairs[.ho_order(pairs[, "row"], pairs[, "col"]), , drop = FALSE]
      data.frame(from = rownames(x$w)[pairs[, "row"]],
                 to = colnames(x$w)[pairs[, "col"]],
                 affinity = x$w[pairs], stringsAsFactors = FALSE)
    },
    restarts = x$restarts
  )
  rownames(out) <- NULL
  .ho_top(out, top)
}

#' @rdname hg_mmsbm
#' @param n Number of rows of the default table to print. Default `10`.
#' @export
print.net_hg_mmsbm <- function(x, n = 10L, ...) {
  .ho_cat(sprintf(
    "Hy-MMSBM mixed-membership communities (%s affinity), k = %d\n",
    if (isTRUE(x$params$assortative)) "assortative" else "full", x$k))
  .ho_cat(sprintf("  Nodes: %d | Hyperedges fitted: %d | D = %d\n",
                  x$n_nodes, x$n_hyperedges, x$max_size))
  .ho_cat(sprintf("  Hyperedges left out: %d of size 1, %d above max_size\n",
                  x$dropped[["singleton"]], x$dropped[["oversize"]]))
  r <- x$restarts
  kept <- r[r$best, , drop = FALSE]
  .ho_cat(sprintf("  Log-likelihood: %.6g | Starts: %d (%d converged)\n",
                  x$loglik, nrow(r), sum(r$converged)))
  .ho_cat(sprintf("  Kept start: %d (%s, %s)\n", kept$run,
                  .ho_n(kept$iterations, "step"),
                  if (isTRUE(kept$converged)) "converged" else "not converged"))
  n_none <- length(x$isolated) + length(x$collapsed)
  if (n_none > 0L) {
    .ho_cat(sprintf("  No membership (NA): %s (%d isolated, %d collapsed)\n",
                    .ho_n(n_none, "node"), length(x$isolated),
                    length(x$collapsed)))
  }
  .ho_print_table(x, n, zap = c("membership", "membership_weight"))
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.net_hg_mmsbm <- function(object, ...) {
  .ho_summary(object, list(communities = .mmsbm_communities(object)))
}

# One row per community: hard size, total membership mass, mean membership
# of its hard members, and the within-community affinity.
.mmsbm_communities <- function(object) {
  hard <- .mmsbm_nodes(object)
  labels <- colnames(object$u)
  data.frame(
    community = labels,
    size = vapply(labels, \(l) sum(hard$community == l, na.rm = TRUE),
                  integer(1L), USE.NAMES = FALSE),
    mass = colSums(object$membership, na.rm = TRUE),
    mean_membership = vapply(labels, \(l) {
      own <- hard$membership[hard$community %in% l]
      if (length(own)) mean(own) else NA_real_
    }, numeric(1L), USE.NAMES = FALSE),
    w_within = diag(object$w),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

#' @rdname hg_mmsbm
#' @param type Character string specifying the type of plot:
#'   * `"membership"` (default): a stacked bar chart of community
#'     memberships for each node, with separate panels for the
#'     hard-assigned communities.
#'   * `"affinity"`: a labeled tile plot of the community affinity
#'     matrix `w`.
#'   * `"restarts"`: a plot of the log-likelihood of each random start,
#'     with point shapes indicating convergence status.
#' @param labels Logical. For `plot(type = "membership")`, whether to
#'   display node names on the axis. By default, labels are displayed
#'   when there are at most 40 nodes.
#' @export
plot.net_hg_mmsbm <- function(x, type = c("membership", "affinity",
                                          "restarts"),
                              labels = NULL, ...) {
  type <- match.arg(type)
  palette <- rep_len(c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                       "#D55E00", "#CC79A7", "#999999", "#000000"), x$k)
  if (type == "affinity") {
    d <- expand.grid(from = colnames(x$w), to = colnames(x$w),
                     stringsAsFactors = FALSE)
    d$w <- x$w[cbind(match(d$from, colnames(x$w)), match(d$to, colnames(x$w)))]
    d$from <- factor(d$from, levels = rev(colnames(x$w)))
    d$to <- factor(d$to, levels = colnames(x$w))
    return(
      ggplot2::ggplot(d, ggplot2::aes(x = .data$to, y = .data$from,
                                      fill = .data$w)) +
        ggplot2::geom_tile(colour = "white") +
        ggplot2::geom_text(ggplot2::aes(label = signif(.data$w, 3)), size = 3) +
        ggplot2::scale_fill_gradient(low = "#FFFFFF", high = "#4A6FE3",
                                     name = "affinity w") +
        ggplot2::labs(x = NULL, y = NULL) +
        ggplot2::theme_minimal(base_size = 12)
    )
  }
  if (type == "restarts") {
    d <- x$restarts
    d$status <- ifelse(d$converged, "converged", "not converged")
    return(
      ggplot2::ggplot(d, ggplot2::aes(x = .data$run, y = .data$log_likelihood,
                                      shape = .data$status)) +
        ggplot2::geom_point(size = 2.5, colour = "#0072B2") +
        ggplot2::geom_point(data = d[d$best, , drop = FALSE], size = 5,
                            shape = 1, colour = "#D55E00") +
        ggplot2::scale_shape_manual(values = c(converged = 16,
                                               `not converged` = 4),
                                    name = NULL) +
        ggplot2::labs(x = "start", y = "log-likelihood",
                      caption = "open circle: the kept start") +
        ggplot2::theme_minimal(base_size = 12)
    )
  }
  memb <- hg_get(x, what = "membership")
  hard <- .mmsbm_nodes(x)
  hard <- hard[!is.na(hard$community), , drop = FALSE]
  node_order <- hard$node[.ho_order(match(hard$community, colnames(x$u)),
                                -hard$membership, hard$node)]
  memb <- memb[memb$node %in% node_order, , drop = FALSE]
  memb$node <- factor(memb$node, levels = node_order)
  memb$community <- factor(memb$community, levels = colnames(x$u))
  memb$panel <- factor(hard$community[match(memb$node, hard$node)],
                       levels = colnames(x$u))
  show_labels <- labels %||% (length(node_order) <= 40L)
  p <- ggplot2::ggplot(memb, ggplot2::aes(x = .data$node, y = .data$membership,
                                          fill = .data$community)) +
    ggplot2::geom_col(width = 1, colour = if (show_labels) "white" else NA,
                      linewidth = 0.2) +
    ggplot2::facet_grid(cols = ggplot2::vars(.data$panel), scales = "free_x",
                        space = "free_x") +
    ggplot2::scale_fill_manual(values = stats::setNames(palette,
                                                        colnames(x$u)),
                               name = "community") +
    ggplot2::scale_y_continuous(limits = c(0, 1 + 1e-9), expand = c(0, 0)) +
    ggplot2::labs(x = "node (panel: largest membership)", y = "membership") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
  if (isTRUE(show_labels)) {
    p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90,
                                                           hjust = 1,
                                                           vjust = 0.5))
  } else {
    p + ggplot2::theme(axis.text.x = ggplot2::element_blank())
  }
}
