# Random hypergraph generators. The model definitions follow HyperG's four
# core samplers, but return hypergraphs' net_hg representation.

#' Generate random hypergraphs
#'
#' Generates a random hypergraph using one of four models, selected by `type`.
#'
#' The `"uniform"` model generates hyperedges containing exactly `k` distinct
#' nodes. The `"regular"` model assigns each node to exactly `k` distinct
#' hyperedges. Both models support unequal sampling weights through `prob`.
#'
#' The `"gnp"` model is an Erdos--Renyi-style model with `n` nodes and `m`
#' hyperedges. Each possible node-hyperedge incidence is sampled independently
#' with probability `p`. If `m` is omitted, the number of hyperedges is drawn
#' from a Poisson distribution with mean `lambda`, which defaults to `n * p`.
#' Empty and singleton hyperedges are retained as valid outcomes of the model.
#'
#' The `"sbm"` model first generates a graph using a stochastic block model.
#' Each sampled pair of nodes is then extended to a hyperedge by adding nodes
#' from the blocks to which the pair belongs. The `impurity` argument controls
#' how many of these additional nodes are replaced, allowing the inclusion of
#' nodes from outside those blocks.
#'
#' Each model accepts its own set of named arguments. Arguments that are not
#' supported by the selected model cause an error.
#'
#' @param type Random hypergraph model. One of `"uniform"` (default),
#'   `"regular"`, `"gnp"` or `"sbm"`.
#' @param ... Named arguments for the selected model, as described below.
#'
#'   **Fixed hyperedge size or fixed node degree (`"uniform"` and `"regular"`)**
#'   \describe{
#'     \item{`n`}{Number of nodes, at least 1.}
#'     \item{`m`}{Number of hyperedges, at least 0 for `"uniform"` and at
#'       least 1 for `"regular"`.}
#'     \item{`k`}{Number of nodes per hyperedge for `"uniform"` (0 to `n`),
#'       or number of hyperedges per node for `"regular"` (0 to `m`).}
#'     \item{`prob`}{Nonnegative sampling weights, one per node for
#'       `"uniform"` or one per hyperedge for `"regular"`. At least `k`
#'       weights must be positive, and their sum must be positive.
#'       Use `NULL` for equal sampling weights.}
#'   }
#'
#'   **Independent incidences (`"gnp"`)**
#'   \describe{
#'     \item{`n`}{Number of nodes, at least 1.}
#'     \item{`p`}{Probability of each node-hyperedge incidence, between
#'       0 and 1.}
#'     \item{`m`}{Fixed number of hyperedges, at least 0. If `NULL` (default),
#'       the number is drawn from a Poisson distribution.}
#'     \item{`lambda`}{Nonnegative mean of the Poisson distribution used
#'       when `m` is omitted. If `NULL`, the mean is `n * p`.}
#'   }
#'
#'   **Stochastic block model (`"sbm"`)**
#'   \describe{
#'     \item{`block_sizes`}{Positive integers specifying the number of nodes
#'       in each block.}
#'     \item{`n`}{Total number of nodes, at least 2. Must equal
#'       `sum(block_sizes)`, which is also the default.}
#'     \item{`P`}{Symmetric matrix of pair-sampling probabilities between
#'       0 and 1, with one row and column per block.}
#'     \item{`d`}{Hyperedge sizes of at least 2, recycled across sampled
#'       pairs. If `variable_size = TRUE`, specifies nonnegative Poisson
#'       means instead.}
#'     \item{`variable_size`}{Logical. If `FALSE` (default), use the fixed
#'       hyperedge sizes specified by `d`. If `TRUE`, draw each hyperedge
#'       size as 2 plus a Poisson random variable with mean `d`.}
#'     \item{`impurity`}{Number of additional hyperedge members to replace.
#'       Defaults to `0`.}
#'     \item{`absolute_purity`}{Logical. If `TRUE` (default), replacement
#'       nodes must belong to blocks other than those of the original pair.}
#'   }
#' @param seed Optional random seed. The caller's random number generator
#'   state is restored on exit.
#' @return A hypergraph of class `net_hg` with binary incidence. For the
#'   `"sbm"` model, the node data returned by `hg_get(x, what = "nodes")`
#'   include a `block` column identifying the planted block of each node.
#' @section Conditions:
#' An error of class `hypergraphs_bad_input` is raised if an argument is
#' unsupported by the selected model, a required argument is missing, or
#' an argument is supplied without a name.
#'
#' The integer-valued arguments `n`, `m`, `k`, `impurity` and `seed` must each
#' be a single whole number within the permitted range. Fractional values,
#' `NA`, `Inf` and values outside the integer range are rejected rather than
#' truncated.
#' @examples
#' uniform <- random_hypergraph("uniform", n = 20, m = 8, k = 3, seed = 1)
#' hg_measures(uniform, what = "distribution", measure = "size")
#' regular <- random_hypergraph("regular", n = 20, m = 8, k = 2, seed = 1)
#' hg_measures(regular, what = "distribution", measure = "hyperdegree")
#' bernoulli <- random_hypergraph("gnp", n = 20, m = 8, p = 0.2, seed = 1)
#' bernoulli
#' blocks <- matrix(c(0.5, 0.05, 0.05, 0.5), 2, 2)
#' planted <- random_hypergraph("sbm", P = blocks, block_sizes = c(10, 10),
#'                              d = 3, seed = 1)
#' hg_get(planted, what = "nodes")
#' @export
random_hypergraph <- function(type = c("uniform", "regular", "gnp", "sbm"),
                              ..., seed = NULL) {
  type <- match.arg(type)
  sampler <- switch(type, uniform = .hgr_sample_uniform,
                    regular = .hgr_sample_regular, gnp = .hgr_sample_gnp,
                    sbm = .hgr_sample_sbm)
  args <- list(...)
  given <- names(args) %||% rep("", length(args))
  if (any(!nzchar(given))) {
    .thg_bad_input("the arguments of random_hypergraph() are given by name")
  }
  formal_args <- formals(sampler)
  unused <- setdiff(given, setdiff(names(formal_args), "seed"))
  if (length(unused)) {
    .thg_bad_input(sprintf("`type = \"%s\"` does not take %s", type,
                           paste0("`", unused, "`", collapse = ", ")))
  }
  # an argument without a default is required by the model
  required <- names(formal_args)[vapply(formal_args, \(a) {
    is.symbol(a) && !nzchar(as.character(a))
  }, logical(1L))]
  absent <- setdiff(required, given)
  if (length(absent)) {
    .thg_bad_input(sprintf("`type = \"%s\"` needs %s", type,
                           paste0("`", absent, "`", collapse = ", ")))
  }
  do.call(sampler, c(args, list(seed = seed)))
}

.hgr_sample_gnp <- function(n, m = NULL, p, lambda = NULL, seed = NULL) {
  n <- .hgr_count(n, "n", minimum = 1L)
  .hgr_probability(p, "p")
  if (!is.null(lambda)) {
    if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0) {
      .ho_input_error("`lambda` must be one non-negative number.")
    }
  }
  .hgr_seed(seed)
  if (is.null(m)) m <- stats::rpois(1L, lambda %||% (n * p))
  m <- .hgr_count(m, "m", minimum = 0L)
  # Draw in edge x node order, then transpose. This is distributionally
  # immaterial but preserves exact seeded parity with HyperG's definition.
  incidence <- if (m == 0L) {
    matrix(integer(0), nrow = n, ncol = 0L)
  } else {
    t(matrix(stats::rbinom(n * m, 1L, p), nrow = m, ncol = n))
  }
  dimnames(incidence) <- list(paste0("V", seq_len(n)),
                              if (m) paste0("h", seq_len(m)) else character())
  .hgr_from_incidence(
    incidence, "random_hypergraph",
    list(model = "gnp", n = n, m = m, p = p, lambda = lambda, seed = seed)
  )
}

.hgr_sample_sbm <- function(n = NULL, P, block_sizes, d, impurity = 0L,
                            variable_size = FALSE, absolute_purity = TRUE,
                            seed = NULL) {
  if (!is.logical(variable_size) || length(variable_size) != 1L ||
      is.na(variable_size) || !is.logical(absolute_purity) ||
      length(absolute_purity) != 1L || is.na(absolute_purity)) {
    .ho_input_error(
      "`variable_size` and `absolute_purity` must be single logicals."
    )
  }
  # whole-number test by rounding, never by as.integer(): a size beyond the
  # integer range would coerce to NA and crash the condition
  if (!is.numeric(block_sizes) || !length(block_sizes) ||
      any(!is.finite(block_sizes)) || any(block_sizes < 1) ||
      any(block_sizes > .Machine$integer.max) ||
      any(block_sizes != round(block_sizes))) {
    .ho_input_error("`block_sizes` must contain positive integers.")
  }
  block_sizes <- as.integer(block_sizes)
  n_blocks <- length(block_sizes)
  n <- .hgr_count(n %||% sum(block_sizes), "n", 2L)
  if (n != sum(block_sizes)) {
    .ho_input_error("`n` must equal sum(`block_sizes`).")
  }
  if (!is.matrix(P) || !is.numeric(P) ||
      !identical(dim(P), c(n_blocks, n_blocks)) || anyNA(P) ||
      any(P < 0 | P > 1) || !isTRUE(all.equal(P, t(P)))) {
    .ho_input_error(
      "`P` must be a symmetric probability matrix matching the blocks."
    )
  }
  if (!is.numeric(d) || !length(d) || any(!is.finite(d)) || any(d < 0)) {
    .ho_input_error("`d` must contain non-negative finite values.")
  }
  if (!variable_size &&
      any(d < 2 | d != round(d) | d > .Machine$integer.max)) {
    .ho_input_error("fixed `d` values must be integers >= 2.")
  }
  impurity <- .hgr_count(impurity, "impurity", 0L)
  .hgr_seed(seed)

  blocks <- rep.int(seq_len(n_blocks), block_sizes)
  pairs <- utils::combn(n, 2L)
  probs <- P[cbind(blocks[pairs[1L, ]], blocks[pairs[2L, ]])]
  keep <- stats::rbinom(ncol(pairs), 1L, probs) == 1L
  pairs <- pairs[, keep, drop = FALSE]
  m <- ncol(pairs)
  target <- if (variable_size) {
    2L + stats::rpois(m, rep(d, length.out = m))
  } else {
    rep(as.integer(d), length.out = m)
  }
  # rpois() returns NA (with a warning) for a mean beyond the integer range
  if (anyNA(target) || any(target > n)) {
    .ho_input_error("sampled hyperedge size exceeds `n`.")
  }

  edges <- lapply(seq_len(m), function(j) {
    endpoints <- pairs[, j]
    endpoint_blocks <- unique(blocks[endpoints])
    eligible <- setdiff(which(blocks %in% endpoint_blocks), endpoints)
    need <- target[j] - 2L
    if (need > length(eligible)) {
      .ho_input_error(
        "not enough nodes in the endpoint blocks for hyperedge size `d`."
      )
    }
    # draw positions, never values: sample(x, size) on a length-one numeric
    # `x` samples from seq_len(x), which would re-draw an endpoint. For a
    # pool longer than one, x[sample.int(length(x), size)] consumes the RNG
    # exactly as sample(x, size) does, so seeded results are unchanged.
    added <- if (need) .hgr_draw(eligible, need) else integer(0)
    edge <- c(endpoints, added)
    replace_n <- min(length(added), impurity)
    # As in HyperG, cross-block dyads in a two-block model cannot receive an
    # outside-block impurity under the absolute-purity rule.
    if (replace_n && !(n_blocks == 2L && length(endpoint_blocks) == 2L)) {
      remove <- .hgr_draw(added, replace_n)
      candidates <- if (absolute_purity) {
        which(!blocks %in% endpoint_blocks)
      } else {
        setdiff(seq_len(n), edge)
      }
      if (length(candidates) < replace_n) {
        .ho_input_error(
          "not enough eligible nodes for the requested `impurity`."
        )
      }
      edge <- c(setdiff(edge, remove), .hgr_draw(candidates, replace_n))
    }
    .ho_sort(edge)
  })
  incidence <- .hgr_edges_to_incidence(edges, n)
  out <- .hgr_from_incidence(
    incidence, "random_hypergraph",
    list(model = "sbm", n = n, P = P, block_sizes = block_sizes, d = d,
         impurity = impurity, variable_size = variable_size,
         absolute_purity = absolute_purity, seed = seed)
  )
  out$blocks <- stats::setNames(blocks, out$nodes)
  out
}

.hgr_sample_uniform <- function(n, m, k, prob = NULL, seed = NULL) {
  n <- .hgr_count(n, "n", 1L)
  m <- .hgr_count(m, "m", 0L)
  k <- .hgr_count(k, "k", 0L)
  if (k > n) {
    .ho_input_error("`k` cannot exceed `n` for a uniform hypergraph.")
  }
  prob <- .hgr_sampling_prob(prob, n, k, "n")
  .hgr_seed(seed)
  incidence <- matrix(0L, n, m,
                      dimnames = list(paste0("V", seq_len(n)),
                                      if (m) paste0("h", seq_len(m)) else
                                        character()))
  # one draw per hyperedge, in hyperedge order (HyperG's draw order)
  rows <- lapply(seq_len(m), \(j) sample.int(n, k, prob = prob))
  if (m && k) {
    incidence[cbind(unlist(rows), rep(seq_len(m), each = k))] <- 1L
  }
  .hgr_from_incidence(
    incidence, "random_hypergraph",
    list(model = "uniform", n = n, m = m, k = k, prob = prob, seed = seed)
  )
}

.hgr_sample_regular <- function(n, m, k, prob = NULL, seed = NULL) {
  n <- .hgr_count(n, "n", 1L)
  m <- .hgr_count(m, "m", 1L)
  k <- .hgr_count(k, "k", 0L)
  if (k > m) {
    .ho_input_error("`k` cannot exceed `m` for a regular hypergraph.")
  }
  prob <- .hgr_sampling_prob(prob, m, k, "m")
  .hgr_seed(seed)
  incidence <- matrix(0L, n, m,
                      dimnames = list(paste0("V", seq_len(n)),
                                      paste0("h", seq_len(m))))
  # one draw per node, in node order (HyperG's draw order)
  columns <- lapply(seq_len(n), \(i) sample.int(m, k, prob = prob))
  if (k) {
    incidence[cbind(rep(seq_len(n), each = k), unlist(columns))] <- 1L
  }
  .hgr_from_incidence(
    incidence, "random_hypergraph",
    list(model = "regular", n = n, m = m, k = k, prob = prob, seed = seed)
  )
}

# Counts go through the shared validator: fractions, NA, Inf and values
# beyond the integer range are refused with `hypergraphs_bad_input` (an
# as.integer() comparison would coerce an out-of-range value to NA).
#' @noRd
.hgr_count <- function(x, name, minimum) {
  .ho_check_count(x, name, min = minimum)
}

# `size` elements of `pool` drawn without replacement, by position, so a
# length-one pool is never read as the range seq_len(pool).
#' @noRd
.hgr_draw <- function(pool, size) {
  pool[sample.int(length(pool), size)]
}

#' @noRd
.hgr_probability <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 || x > 1) {
    .ho_input_error(sprintf("`%s` must be one probability in [0, 1].", name))
  }
  invisible(x)
}

#' @noRd
.hgr_sampling_prob <- function(prob, size, k, size_name) {
  # Explicit equal weights preserve seeded parity with HyperG's calls to
  # sample(..., prob = rep(1 / size, size)).
  if (is.null(prob)) return(rep(1 / size, size))
  if (!is.numeric(prob) || length(prob) != size || any(!is.finite(prob)) ||
      any(prob < 0) || sum(prob) <= 0 || sum(prob > 0) < k) {
    .ho_input_error(sprintf(
      paste0("`prob` must contain %s non-negative finite weights ",
             "with at least `k` positive values."),
      size_name
    ))
  }
  prob
}

# Set a local RNG scope and restore the exact caller state at function exit.
#' @noRd
.hgr_seed <- function(seed) {
  if (is.null(seed)) return(invisible(NULL))
  seed <- .hgr_count(seed, "seed", 0L)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
  caller <- parent.frame()
  do.call(on.exit, list(substitute({
    if (HAD) {
      assign(".Random.seed", OLD, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, list(HAD = had_seed, OLD = old_seed)), add = TRUE), envir = caller)
  set.seed(seed)
  invisible(NULL)
}

#' @noRd
.hgr_edges_to_incidence <- function(edges, n) {
  m <- length(edges)
  out <- matrix(0L, n, m,
                dimnames = list(paste0("V", seq_len(n)),
                                if (m) paste0("h", seq_len(m)) else
                                  character()))
  if (m && sum(lengths(edges))) {
    out[cbind(unlist(edges, use.names = FALSE),
              rep.int(seq_len(m), lengths(edges)))] <- 1L
  }
  out
}

#' @noRd
.hgr_from_incidence <- function(incidence, source, params) {
  incidence <- as.matrix(incidence)
  storage.mode(incidence) <- "integer"
  n <- nrow(incidence)
  m <- ncol(incidence)
  rownames(incidence) <- rownames(incidence) %||% paste0("V", seq_len(n))
  colnames(incidence) <- colnames(incidence) %||%
    if (m) paste0("h", seq_len(m)) else character()
  edges <- lapply(seq_len(m), function(j) unname(which(incidence[, j] > 0L)))
  sizes <- lengths(edges)
  size_dist <- if (length(sizes)) {
    tab <- table(sizes)
    stats::setNames(as.integer(tab), paste0("size_", names(tab)))
  } else integer(0)
  params$source <- source
  structure(list(
    hyperedges = edges,
    incidence = incidence,
    nodes = rownames(incidence),
    n_nodes = n,
    n_hyperedges = m,
    size_distribution = size_dist,
    params = params
  ), class = "net_hg")
}
