# ---- Wasserstein distance between persistence diagrams ----
#
# hg_wasserstein() is hypergraphs' own verb on the persistent_homology
# objects hg_homology() returns (hg_homology(), hg_bottleneck() and
# hg_landscape() wrap the Nestimate estimators). It needs
# two Nestimate internals, kept as private copies because `:::` is not
# allowed: .ph_as_diagram() and .is_essential(). Their identity with
# Nestimate's is asserted in
# local_testing_and_equivalence/test-identity-nestimate-simplicial.R.

#' @noRd
.ph_as_diagram <- function(x) {
  if (inherits(x, "persistent_homology")) return(x$persistence)
  if (is.data.frame(x)) {
    need <- c("dimension", "birth", "death")
    if (!all(need %in% names(x))) {
      stop(errorCondition(paste0("data.frame must have columns: ",
           paste(need, collapse = ", ")),
           class = "nestimate_bad_input", call = NULL))
    }
    return(x[, c("dimension", "birth", "death")])
  }
  stop(errorCondition("d1/d2 must be persistent_homology or data.frame.",
                      class = "nestimate_bad_input", call = NULL))
}

#' @noRd
.is_essential <- function(p) {
  # death 0 marks an essential class in the clique encoding only when the
  # class was born (birth > 0); a (0, 0) pair is a zero-length finite point,
  # as persistence_landscape() reads it
  is.infinite(p$death) | (p$death == 0 & p$birth > 0)
}

# Which rows of a diagram are essential classes. A persistent_homology
# object says how it writes them: in clique mode (a descending similarity
# scale, Nestimate's convention and that of window complexes) death = 0 or
# Inf, the Nestimate rule kept in .is_essential(); in Vietoris-Rips mode
# death = Inf only, since a Rips class can die at scale 0. A plain data
# frame carries no mode, so only the standard death = Inf marks an
# essential class there and death = 0 is an ordinary finite death.
.ph_essential <- function(x, diagram) {
  if (inherits(x, "persistent_homology") &&
      !identical(x$mode %||% "clique", "vr")) {
    return(.is_essential(diagram))
  }
  is.infinite(diagram$death)
}

# A persistence diagram argument: a persistent_homology object or a data
# frame with columns dimension, birth and death. Anything else is refused
# with hypergraphs_bad_input before the diagram is read (.ph_as_diagram(),
# kept identical to Nestimate's, raises a plain error).
.ph_check_input <- function(x, arg) {
  if (inherits(x, "persistent_homology")) return(invisible(NULL))
  if (!is.data.frame(x)) {
    .ho_input_error(sprintf(paste0(
      "`%s` must be a persistent_homology object from hg_homology() or a ",
      "data.frame with columns dimension, birth, death"), arg))
  }
  absent <- setdiff(c("dimension", "birth", "death"), names(x))
  if (length(absent)) {
    .ho_input_error(sprintf("`%s` lacks the column%s %s", arg,
                            if (length(absent) == 1L) "" else "s",
                            paste(absent, collapse = ", ")))
  }
  invisible(NULL)
}

# The `dimension` argument of a diagram distance: NULL, or whole numbers
# >= 0.
.ph_check_dimension <- function(dimension) {
  if (is.null(dimension)) return(NULL)
  ok <- is.numeric(dimension) && !is.factor(dimension) &&
    all(is.finite(dimension)) && all(dimension >= 0) &&
    all(abs(dimension - round(dimension)) < sqrt(.Machine$double.eps))
  if (!ok) {
    .ho_input_error("`dimension` must be NULL or whole numbers >= 0")
  }
  as.integer(round(dimension))
}

# Diagram coordinates a distance can be computed from: integer dimensions,
# finite births, deaths finite or Inf.
.ph_check_diagram <- function(diagram, arg) {
  ok <- is.numeric(diagram$dimension) && is.numeric(diagram$birth) &&
    is.numeric(diagram$death) && all(is.finite(diagram$dimension)) &&
    all(diagram$dimension >= 0) &&
    all(diagram$dimension == round(diagram$dimension)) &&
    all(is.finite(diagram$birth)) && !anyNA(diagram$death) &&
    !any(diagram$death == -Inf)
  if (!ok) {
    .ho_input_error(sprintf(paste0(
      "`%s` must hold finite whole-number dimensions >= 0, finite births and deaths ",
      "that are finite or Inf"), arg))
  }
  invisible(NULL)
}

#' Wasserstein distance between persistence diagrams
#'
#' Computes the finite-order Wasserstein distance between persistence
#' diagrams. For order \eqn{q}, the distance is the \eqn{q}-th root of
#' the minimum sum of matching costs raised to the power \eqn{q}, taken
#' over all bijections between diagram points augmented with copies of
#' the diagonal. Point-to-point costs are measured using an \eqn{L_p}
#' ground metric. The default, `internal_p = Inf`, corresponds to the
#' \eqn{L_\infty} convention used by GUDHI.
#'
#' Finite points can be matched to the diagonal, whereas essential
#' classes can only be matched to other essential classes. If the
#' diagrams contain different numbers of essential classes in a given
#' dimension, the distance for that dimension is `Inf`.
#'
#' Objects returned by [hg_homology()] identify essential classes
#' internally: `death = Inf` in Vietoris--Rips mode and `death = 0`
#' in clique mode or for a window complex. In a data frame, essential
#' classes must have `death = Inf`; a death value of zero is treated
#' as finite.
#'
#' The finite assignment problem is solved exactly using a native
#' implementation of the Hungarian algorithm. No optional optimization
#' package is required. Coordinates are rescaled before computing
#' distances to prevent overflow for large orders or wide coordinate
#' ranges.
#'
#' @param d1,d2 `persistent_homology` objects returned by
#'   [hg_homology()], or data frames with columns `dimension`, `birth`,
#'   and `death`. Birth values must be finite; death values may be
#'   finite or `Inf`. Invalid diagrams raise `hypergraphs_bad_input`.
#' @param dimension Integer vector specifying the homological dimensions
#'   to compare. The default, `NULL`, compares all dimensions present
#'   in either diagram.
#' @param order Finite numeric value greater than or equal to one,
#'   specifying the Wasserstein order. Common choices are `1` and `2`.
#' @param internal_p Numeric value greater than or equal to one,
#'   specifying the order of the ground metric. The default is `Inf`.
#'
#' @return A named numeric vector containing one distance per requested
#'   dimension, with names of the form `"dim_<k>"`.
#'
#' @examples
#' d1 <- data.frame(dimension = 0L, birth = 0, death = 2)
#' d2 <- data.frame(dimension = 0L, birth = 0, death = 3)
#' hg_wasserstein(d1, d2)
#'
#' @export
hg_wasserstein <- function(d1, d2, dimension = NULL, order = 1,
                           internal_p = Inf) {
  .ph_check_input(d1, "d1")
  .ph_check_input(d2, "d2")
  df1 <- .ph_as_diagram(d1)
  df2 <- .ph_as_diagram(d2)
  .ph_check_diagram(df1, "d1")
  .ph_check_diagram(df2, "d2")
  ess1 <- .ph_essential(d1, df1)
  ess2 <- .ph_essential(d2, df2)
  if (!(is.numeric(order) && length(order) == 1L && is.finite(order) &&
        order >= 1)) {
    .ho_input_error("`order` must be one finite number >= 1.")
  }
  if (!(is.numeric(internal_p) && length(internal_p) == 1L &&
        !is.na(internal_p) && internal_p >= 1)) {
    .ho_input_error("`internal_p` must be one number >= 1 or Inf.")
  }
  dims <- if (is.null(dimension)) {
    .ho_sort(unique(c(df1$dimension, df2$dimension)))
  } else {
    .ph_check_dimension(dimension)
  }
  if (length(dims) == 0L) {
    return(stats::setNames(numeric(0), character(0)))
  }
  out <- vapply(dims, function(k) {
    in1 <- df1$dimension == k
    in2 <- df2$dimension == k
    .wasserstein_one_dim(
      df1[in1, , drop = FALSE], df2[in2, , drop = FALSE],
      ess1 = ess1[in1], ess2 = ess2[in2],
      order = order, internal_p = internal_p
    )
  }, numeric(1))
  stats::setNames(out, paste0("dim_", dims))
}

# The distance of one dimension. Every cost -- an essential pair's birth
# difference, a point-to-point or point-to-diagonal ground distance -- is
# divided by the largest of them before it is raised to `order`, and the
# result is scaled back: s * (sum((c / s)^order))^(1 / order) equals
# (sum(c^order))^(1 / order) without overflowing for a large order or a
# wide coordinate range.
#' @noRd
.wasserstein_one_dim <- function(p1, p2, ess1, ess2, order, internal_p) {
  ess_b1 <- .ho_sort(p1$birth[ess1])
  ess_b2 <- .ho_sort(p2$birth[ess2])
  if (length(ess_b1) != length(ess_b2)) return(Inf)
  ess_cost <- abs(ess_b1 - ess_b2)

  fin1 <- as.matrix(p1[!ess1, c("birth", "death"), drop = FALSE])
  fin2 <- as.matrix(p2[!ess2, c("birth", "death"), drop = FALSE])
  costs <- .wasserstein_ground_costs(fin1, fin2, internal_p)
  # An essential birth displacement cannot be avoided by matching to the
  # diagonal; if it overflows, so does the distance. A finite pair cost,
  # however, need not occur in the optimal assignment (even self-distance
  # used to become Inf when two distant points had an overflowing cross-cost).
  if (any(!is.finite(ess_cost))) return(Inf)
  coordinate_scale <- 1
  if (any(!is.finite(c(costs$pair, costs$diag1, costs$diag2)))) {
    coordinate_scale <- max(abs(c(fin1, fin2)))
    costs <- .wasserstein_ground_costs(fin1, fin2, internal_p,
                                       scale = coordinate_scale)
    ess_cost <- ess_cost / coordinate_scale
  }
  scale <- max(0, ess_cost, costs$pair, costs$diag1, costs$diag2)
  if (!is.finite(scale) || scale == 0) return(scale)
  essential_power <- sum((ess_cost / scale) ^ order)
  finite_power <- .wasserstein_assignment(costs, scale, order)
  coordinate_scale * (scale * (essential_power + finite_power) ^ (1 / order))
}

# The L_p norm of (a, b) elementwise, computed on max-scaled entries so a
# large finite p neither overflows nor underflows.
.lp_norm2 <- function(a, b, p) {
  if (is.infinite(p)) return(pmax(a, b))
  m <- pmax(a, b)
  out <- m * ((a / ifelse(m > 0, m, 1)) ^ p +
                (b / ifelse(m > 0, m, 1)) ^ p) ^ (1 / p)
  out[m == 0] <- 0
  out[is.infinite(m)] <- Inf
  out
}

# Ground distances of the finite points: point to point (n1 x n2) and each
# point to the diagonal. The diagonal distance of (b, d) under L_p is
# |d - b| / 2^(1 - 1/p), and |d - b| / 2 under L_infinity.
.wasserstein_ground_costs <- function(p1, p2, internal_p, scale = 1) {
  # Subtract first when possible to retain small displacements on a large
  # common offset; scale before subtracting only when subtraction overflows.
  difference <- function(a, b) {
    out <- abs(a - b) / scale
    overflow <- is.infinite(out)
    out[overflow] <- abs(a[overflow] / scale - b[overflow] / scale)
    out
  }
  diagonal_cost <- function(p) {
    persistence <- difference(p[, "death"], p[, "birth"])
    if (is.infinite(internal_p)) {
      persistence / 2
    } else {
      persistence / (2 ^ (1 - 1 / internal_p))
    }
  }
  n1 <- nrow(p1)
  n2 <- nrow(p2)
  pair <- matrix(numeric(0), n1, n2)
  if (n1 && n2) {
    db <- outer(p1[, "birth"], p2[, "birth"], difference)
    dd <- outer(p1[, "death"], p2[, "death"], difference)
    pair <- matrix(.lp_norm2(db, dd, internal_p), n1, n2)
  }
  list(pair = pair,
       diag1 = if (n1) diagonal_cost(p1) else numeric(0),
       diag2 = if (n2) diagonal_cost(p2) else numeric(0))
}

# Minimum total of (cost / scale)^order over the matchings of the finite
# points, each point matched to a point of the other diagram or to the
# diagonal.
.wasserstein_assignment <- function(costs, scale, order) {
  n1 <- length(costs$diag1)
  n2 <- length(costs$diag2)
  if (n1 + n2 == 0L) return(0)
  # Augment both diagrams with enough diagonal copies to make the matching
  # square. Diagonal copies are interchangeable: each top-right row has its
  # point's projection cost, each bottom-left column has its point's cost.
  size <- n1 + n2
  cost <- matrix(0, size, size)
  if (n1 && n2) cost[seq_len(n1), seq_len(n2)] <- (costs$pair / scale) ^ order
  if (n1) {
    cost[seq_len(n1), n2 + seq_len(n1)] <-
      matrix((costs$diag1 / scale) ^ order, nrow = n1, ncol = n1)
  }
  if (n2) {
    cost[n1 + seq_len(n2), seq_len(n2)] <-
      matrix((costs$diag2 / scale) ^ order, nrow = n2, ncol = n2,
             byrow = TRUE)
  }
  .hungarian_min_cost(cost)
}

# Exact minimum-cost perfect assignment for a finite square cost matrix.
# This potential-based Hungarian implementation is O(n^3) and deliberately
# internal so diagram distances do not acquire a dependency on `clue`.
#' @noRd
.hungarian_min_cost <- function(cost) {
  n <- nrow(cost)
  if (n == 0L) return(0)
  if (ncol(cost) != n || any(!is.finite(cost))) {
    stop("internal assignment cost must be a finite square matrix",
         call. = FALSE)
  }
  u <- numeric(n + 1L)
  v <- numeric(n + 1L)
  p <- integer(n + 1L)
  way <- integer(n + 1L)

  # Sequential augmenting paths update the dual potentials and matching.
  for (i in seq_len(n)) {
    p[1L] <- i
    j0 <- 1L
    minv <- rep(Inf, n + 1L)
    used <- logical(n + 1L)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 0L
      for (j in 2L:(n + 1L)) {
        if (!used[j]) {
          cur <- cost[i0, j - 1L] - u[i0 + 1L] - v[j]
          if (cur < minv[j]) {
            minv[j] <- cur
            way[j] <- j0
          }
          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }
      for (j in seq_len(n + 1L)) {
        if (used[j]) {
          u[p[j] + 1L] <- u[p[j] + 1L] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) break
    }
  }
  -v[1L]
}

# =========================================================================
# Persistence landscapes (Bubenik 2015)
# =========================================================================

#' Extract a persistence landscape as a table
#'
#' @param x A `persistence_landscape` object returned by [hg_landscape()].
#' @param what The table to extract. The only supported value is
#'   `"landscape"`.
#' @param ... Unused. Unknown arguments raise `hypergraphs_bad_input`.
#' @param k Integer specifying the landscape level to retain, or `NULL`
#'   to retain all levels.
#' @param top Integer specifying the maximum number of rows to return
#'   after filtering by `k`. The default, `NULL`, returns all remaining
#'   rows.
#' @return A data frame with one row per landscape level and grid point,
#'   containing the columns `k` (landscape level), `t` (filtration
#'   value), and `value` (landscape height).
#'
#' @examples
#' set.seed(1)
#' w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
#' w <- (w + t(w)) / 2
#' diag(w) <- 0
#' pl <- hg_landscape(hg_homology(w, n_steps = 10),
#'                             dimension = 0)
#' hg_get(pl, k = 1, top = 5)
#' @export
hg_get.persistence_landscape <- function(x, what = "landscape", ...,
                                         k = NULL, top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `persistence_landscape`")
  .ho_match_what(what, "landscape")
  out <- x$landscape
  if (!is.null(k)) {
    k <- .ho_check_count(k, "k")
    out <- out[out$k == k, , drop = FALSE]
  }
  rownames(out) <- NULL
  .ho_top(out, top)
}
