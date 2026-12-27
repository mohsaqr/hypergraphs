# Sparse core (v0.4 scale mandate). Large corpora as Matrix::dgCMatrix
# incidences, with every heavy computation expressed as sparse mat-vec
# operators: PageRank by power iteration, transduction by conjugate
# gradient on the similarity operator, spectral clustering by RSpectra
# partial eigenpairs. The shipped dense engines
# (HyperNetX-parity-verified) are the equivalence oracle: sparse and dense
# must agree on every small corpus (tested to 1e-8 or better).

.thg_is_sparse <- function(hg) methods::is(hg$incidence, "sparseMatrix")

# Any Matrix/base matrix -> every stored cell as a general (dgT) triplet.
# Coercing straight to "TsparseMatrix" keeps Matrix's packed storage: a
# symmetric matrix becomes a dsTMatrix holding only the upper triangle and a
# unit-triangular one omits its diagonal, so reading @i/@j/@x would silently
# drop cells. Going through "generalMatrix" expands them first. A base
# matrix enters through Matrix::Matrix(): as() alone finds no coercion
# method until the Matrix namespace is loaded, which an installed package
# on a dense-only path has not done.
.thg_general_triplet <- function(x) {
  if (!methods::is(x, "Matrix")) x <- Matrix::Matrix(x, sparse = TRUE)
  methods::as(methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix"),
              "TsparseMatrix")
}

# Sparse bipartite constructor mirroring hypergraph_membership():
# sorted vertex/edge names, summed weights, same top-level fields
# (including the `hyperedges` member lists every reader relies on).
.thg_sparse_bipartite <- function(long, node, hyperedge, weight) {
  member <- node
  vertices <- .ho_sort(unique(long[[member]]))
  edges <- .ho_sort(unique(long[[hyperedge]]))
  incidence <- Matrix::sparseMatrix(
    i = match(long[[member]], vertices),
    j = match(long[[hyperedge]], edges),
    x = as.numeric(long[[weight]]),
    dims = c(length(vertices), length(edges)),
    dimnames = list(vertices, edges)
  )
  .thg_from_incidence(incidence, params = list(sparse = TRUE))
}

# Hayashi SD+1 default edge weights, computed on the dgCMatrix slots
# without densifying: population SD of each column's non-zeros, plus one.
# An empty column has no members to disperse and gets weight 1, as in the
# dense .hl_default_edge_weights() (0/0 would otherwise be NaN).
.thg_sparse_edge_weights <- function(incidence) {
  csp <- methods::as(methods::as(incidence, "CsparseMatrix"), "generalMatrix")
  # Centred deviations avoid cancellation in E[X^2] - E[X]^2 when
  # the weights have a large common offset. Read only stored entries;
  # explicit zeros are not members, just as on the dense path.
  vapply(seq_len(ncol(csp)), function(j) {
    first <- csp@p[j] + 1L
    last <- csp@p[j + 1L]
    if (first > last) return(1)
    x <- csp@x[seq.int(first, last)]
    x <- x[x > 0]
    if (length(x)) .hl_pop_sd(x) + 1 else 1
  }, numeric(1L))
}

# Per-hyperedge scale w(e) / delta(e) of the EDVW walk. An empty hyperedge
# (delta = 0) can never be picked by a walker, so it contributes nothing:
# scale 0 instead of w / 0 = Inf, which would turn 0 * Inf into NaN.
.thg_edge_scale <- function(w, delta) {
  ifelse(delta > 0, w / delta, 0)
}

# Connectivity by alternating vertex -> edge -> vertex BFS, never forming
# the vertex-vertex co-membership matrix (which densifies at scale).
.thg_sparse_connected <- function(membership) {
  n <- nrow(membership)
  if (n == 1L) return(TRUE)
  reached <- c(TRUE, rep(FALSE, n - 1L))
  # frontier expansion, bounded by n iterations; sequential by nature
  repeat {
    edge_hit <- as.numeric(Matrix::crossprod(membership, reached)) > 0
    nxt <- reached | (as.numeric(membership %*% edge_hit) > 0)
    if (identical(nxt, reached)) break
    reached <- nxt
  }
  all(reached)
}

# EDVW walk operators over a (sparse or dense) incidence: left action
# v |-> vP, right actions P v and t(P) v, all as mat-vec chains.
# With `dangling = TRUE` a vertex in no hyperedge is allowed: its row of the
# walk is zero (the left action sends its mass nowhere; hg_pagerank() hands
# that mass to the teleport distribution) and `dangling` flags it.
.thg_walk_operators <- function(hg, edge_weights = NULL, dangling = FALSE) {
  incidence <- hg$incidence
  membership <- (incidence > 0) * 1
  w <- .hl_check_edge_weights(edge_weights, ncol(incidence)) %||%
    hg$window_counts %||% .thg_sparse_edge_weights(incidence)
  delta <- as.numeric(Matrix::colSums(incidence))
  d_v <- as.numeric(membership %*% w)
  is_dangling <- !(d_v > 0)
  if (any(is_dangling) && !dangling) {
    stop(errorCondition(
      "every vertex must belong to at least one hyperedge",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  # a dangling vertex has an all-zero membership row, so any finite divisor
  # gives it a zero row of the walk
  d_v[is_dangling] <- 1
  scale_e <- .thg_edge_scale(w, delta)
  list(
    left = function(v) {
      as.numeric(Matrix::crossprod(membership, v / d_v) * scale_e) |>
        (\(z) as.numeric(incidence %*% z))()
    },
    right = function(v) {
      as.numeric(membership %*% (scale_e *
        as.numeric(Matrix::crossprod(incidence, v)))) / d_v
    },
    d_v = d_v, delta = delta, w = w, dangling = is_dangling,
    membership = membership, incidence = incidence
  )
}

# Stationary distribution of the EDVW walk by power iteration on the left
# action (sequential fixed point; bounded, convergence surfaced).
.thg_sparse_stationary <- function(ops, tol = 1e-13, max_iter = 20000L) {
  n <- length(ops$d_v)
  pi_vec <- rep(1 / n, n)
  iter <- 0L
  # power iteration: sequential dependence between iterates
  while (iter < max_iter) {
    iter <- iter + 1L
    nxt <- ops$left(pi_vec)
    nxt <- nxt / sum(nxt)
    if (sum(abs(nxt - pi_vec)) < tol) {
      return(nxt)
    }
    pi_vec <- nxt
  }
  warning(warningCondition(
    sprintf("stationary distribution not converged in %d iterations",
            max_iter),
    class = "hypergraphs_no_converge"
  ))
  pi_vec
}

# Similarity operator S for the chosen Laplacian type (S = I - L), as a
# symmetric mat-vec, plus the stationary distribution it implies.
.thg_similarity_operator <- function(hg, type, edge_weights = NULL) {
  incidence <- hg$incidence
  membership <- (incidence > 0) * 1
  if (!.thg_sparse_connected(membership)) {
    stop(errorCondition(
      paste0("The hypergraph is not connected; the random walk has no ",
             "unique stationary distribution. Analyze components ",
             "separately."),
      class = "hypergraphs_hypergraph_disconnected", call = NULL
    ))
  }
  if (identical(type, "zhou")) {
    w <- .hl_check_edge_weights(edge_weights, ncol(incidence)) %||%
      hg$window_counts %||% rep(1, ncol(incidence))
    delta <- as.numeric(Matrix::colSums(membership))
    d_v <- as.numeric(membership %*% w)
    root_d <- sqrt(d_v)
    scale_e <- .thg_edge_scale(w, delta)
    pi_v <- d_v / sum(d_v)
    smult <- function(v) {
      z <- as.numeric(Matrix::crossprod(membership, v / root_d)) * scale_e
      as.numeric(membership %*% z) / root_d
    }
  } else {
    ops <- .thg_walk_operators(hg, edge_weights)
    w <- ops$w
    pi_v <- .thg_sparse_stationary(ops)
    root_pi <- sqrt(pi_v)
    smult <- function(v) {
      g <- root_pi * ops$right(v / root_pi)
      gt <- ops$left(root_pi * v) / root_pi
      (g + gt) / 2
    }
  }
  names(pi_v) <- rownames(incidence)
  list(smult = smult, pi = pi_v, w = w, n = nrow(incidence))
}

# Conjugate gradient for (I - xi * S) x = b; SPD because the spectrum of S
# lies in [-1, 1] and xi < 1.
.thg_cg <- function(smult, b, xi, tol = 1e-12, max_iter = 10000L) {
  x <- numeric(length(b))
  r <- b
  p <- r
  rs <- sum(r^2)
  iter <- 0L
  # CG: each step depends on the previous residual; sequential by nature
  while (iter < max_iter && sqrt(rs) > tol) {
    iter <- iter + 1L
    ap <- p - xi * smult(p)
    alpha <- rs / sum(p * ap)
    x <- x + alpha * p
    r <- r - alpha * ap
    rs_new <- sum(r^2)
    p <- r + (rs_new / rs) * p
    rs <- rs_new
  }
  if (sqrt(rs) > tol) {
    warning(warningCondition(
      sprintf("conjugate gradient not converged in %d iterations", max_iter),
      class = "hypergraphs_no_converge"
    ))
  }
  x
}

# Sparse spectral clustering: top-k eigenpairs of S (= bottom-k of L)
# through RSpectra's function interface, then the same row-normalized
# k-means as the dense engine.
# The Laplacian eigenvalues a sparse fit reports, in increasing order, with
# their eigenvectors: the k + 1 smallest, from the k + 1 largest of the
# similarity S = I - L. The solver returns at most n - 1 of the n, so for
# k = n - 1 the last one is what the trace of S leaves over, taken from one
# product per unit vector. Without it the tie between eigenvalues k and
# k + 1 could not be seen there, and the dense engine would warn of a tied
# spectrum where this one stayed silent.
.thg_sparse_spectrum <- function(sim, k, n) {
  eig <- RSpectra::eigs_sym(
    \(x, args) sim$smult(x), k = min(k + 1L, n - 1L), which = "LA", n = n
  )
  similarity <- eig$values
  if (length(similarity) == n - 1L && length(similarity) < k + 1L) {
    trace <- sum(vapply(seq_len(n), \(i) {
      sim$smult(replace(numeric(n), i, 1))[[i]]
    }, numeric(1L)))
    similarity <- c(similarity, trace - sum(similarity))
  }
  list(values = .hl_zap_spectrum(1 - similarity, n), vectors = eig$vectors,
       n_converged = length(eig$values))
}

.thg_sparse_cluster <- function(hg, k, type, edge_weights, nstart, seed,
                                spectrum_only = FALSE) {
  # The dense engine's count contract, through the same validators as
  # .hg_cluster_fit(): a whole `k` in [2, n_nodes - 1] (.hl_check_k(),
  # hypergraph_laplacian.R) and a whole `nstart` >= 1, checked before the
  # connectivity search and the eigensolver allocate anything.
  n <- hg$n_nodes
  k <- .hl_check_k(k, n)
  nstart <- .ho_check_count(nstart, "nstart")
  sim <- .thg_similarity_operator(hg, type, edge_weights)
  eig <- .thg_sparse_spectrum(sim, k, n)
  if (eig$n_converged < k) {
    stop(errorCondition(
      "partial eigendecomposition did not converge; try the dense engine",
      class = "hypergraphs_no_converge", call = NULL
    ))
  }
  # increasing: smallest of L
  lap_values <- eig$values
  # the spectrum alone: no embedding, no partition and no random draw
  if (spectrum_only) return(list(eigenvalues = lap_values))
  .hl_check_eigengap(lap_values, k)
  U <- eig$vectors[, seq_len(k), drop = FALSE]
  row_norm <- sqrt(rowSums(U^2))
  nz <- row_norm > 0
  U[nz, ] <- U[nz, , drop = FALSE] / row_norm[nz]

  if (!is.null(seed)) .ho_local_seed(seed)
  km <- .ho_kmeans(U, k, nstart = as.integer(nstart), iter.max = 100L)
  relabel <- match(km$cluster, unique(km$cluster))
  cluster_lab <- paste("Cluster", relabel)
  clusters <- data.frame(node = hg$nodes, cluster = cluster_lab,
                         stringsAsFactors = FALSE)
  dimnames(U) <- list(hg$nodes, paste0("dim", seq_len(k)))
  sizes <- as.data.frame(table(cluster = cluster_lab),
                         stringsAsFactors = FALSE)
  names(sizes) <- c("cluster", "size")
  sizes <- sizes[.ho_order(sizes$cluster), , drop = FALSE]
  rownames(sizes) <- NULL

  structure(
    list(
      clusters = clusters,
      embedding = U,
      k = as.integer(k),
      type = type,
      algorithm = "spectral",
      eigenvalues = lap_values,
      eigengap = if (length(lap_values) > k) {
        lap_values[k + 1L] - lap_values[k]
      } else {
        NA_real_
      },
      sizes = sizes,
      pi = sim$pi,
      n_nodes = n,
      n_hyperedges = hg$n_hyperedges,
      params = list(edge_weights = sim$w, nstart = as.integer(nstart),
                    seed = seed, tot_withinss = km$tot.withinss,
                    sparse = TRUE)
    ),
    class = "net_hg_cluster"
  )
}

# SymNMF clustering of a sparse hypergraph (RDC-Sym, Hayashi et al. 2020).
# SymNMF factorises the n_nodes x n_nodes similarity S = I - L, which is
# dense whatever the incidence, so it is built once from the sparse
# operator .hl_build() returns; the dense engine's full eigendecomposition
# is not needed (the factorisation does not use it) and the eigenvalues
# reported are the k + 1 smallest of L, as for the sparse spectral fit.
# A similarity beyond .THG_SYMNMF_MAX_NODES nodes would not fit in memory
# alongside the factorisation's working copies, so it is refused.
.THG_SYMNMF_MAX_NODES <- 15000L
.thg_sparse_symnmf <- function(hg, k, type, edge_weights, nstart, seed,
                               max_iter, tol, parallel = FALSE,
                               n_cores = 2L,
                               max_nodes = .THG_SYMNMF_MAX_NODES,
                               spectrum_only = FALSE) {
  n <- hg$n_nodes
  k <- .hl_check_k(k, n)
  nstart <- .ho_check_count(nstart, "nstart")
  max_iter <- .ho_check_count(max_iter, "max_iter")
  tol <- .hg_check_tol(tol)
  # the spectrum alone needs neither the dense similarity nor a factor
  if (spectrum_only) {
    sim <- .thg_similarity_operator(hg, type, edge_weights)
    return(list(eigenvalues = .thg_sparse_spectrum(sim, k, n)$values))
  }
  if (n > max_nodes) {
    stop(errorCondition(
      sprintf(paste0("SymNMF factorises a dense %d x %d similarity (%.1f GB); ",
                     "it is limited to %d nodes"),
              n, n, 8 * n^2 / 1e9, max_nodes),
      class = "hypergraphs_sparse_too_large", call = NULL
    ))
  }
  parts <- .hl_build(hg, type = type, edge_weights = edge_weights)
  similarity <- as.matrix(Matrix::Diagonal(n) - parts$L)
  # S is non-negative analytically; remove only floating-point undershoot.
  if (min(similarity) < -1e-10) {
    stop("`I - L` has negative entries and cannot be factorized by SymNMF.",
         call. = FALSE)
  }
  similarity <- pmax((similarity + t(similarity)) / 2, 0)
  fit <- .hl_symnmf(similarity, k = k, nstart = nstart, seed = seed,
                    max_iter = max_iter, tol = tol, parallel = parallel,
                    n_cores = n_cores)
  rm(similarity)
  sim <- .thg_similarity_operator(hg, type, edge_weights)
  lap_values <- .thg_sparse_spectrum(sim, k, n)$values
  U <- fit$factor
  assignment <- max.col(U, ties.method = "first")
  relabel <- match(assignment, unique(assignment))
  cluster_lab <- paste("Cluster", relabel)
  clusters <- data.frame(node = hg$nodes, cluster = cluster_lab,
                         stringsAsFactors = FALSE)
  dimnames(U) <- list(hg$nodes, paste0("dim", seq_len(k)))
  sizes <- as.data.frame(table(cluster = cluster_lab),
                         stringsAsFactors = FALSE)
  names(sizes) <- c("cluster", "size")
  sizes <- sizes[.ho_order(sizes$cluster), , drop = FALSE]
  rownames(sizes) <- NULL

  structure(
    list(
      clusters = clusters,
      embedding = U,
      k = as.integer(k),
      type = type,
      algorithm = "symnmf",
      eigenvalues = lap_values,
      eigengap = if (length(lap_values) > k) {
        lap_values[k + 1L] - lap_values[k]
      } else {
        NA_real_
      },
      sizes = sizes,
      pi = parts$pi,
      n_nodes = n,
      n_hyperedges = hg$n_hyperedges,
      params = c(list(edge_weights = parts$w, nstart = as.integer(nstart),
                      seed = seed, max_iter = as.integer(max_iter), tol = tol,
                      sparse = TRUE),
                 fit[c("objective", "objective_history", "iterations",
                       "converged", "restart")])
    ),
    class = "net_hg_cluster"
  )
}

# Sparse transduction: the dense engine's closed form, solved per class by
# conjugate gradient on the similarity operator.
.thg_sparse_transduction <- function(hg, labels, xi, type, edge_weights,
                                     normalization = "none") {
  n <- hg$n_nodes
  nodes <- hg$nodes
  .hl_check_xi(xi)
  lab <- .hl_full_labels(labels, nodes, hg)
  classes <- .ho_sort(unique(lab[!is.na(lab)]))
  sim <- .thg_similarity_operator(hg, type, edge_weights)
  F_scores <- vapply(classes, \(cl) {
    y <- as.numeric(!is.na(lab) & lab == cl)
    (1 - xi) * .thg_cg(sim$smult, y, xi = xi)
  }, numeric(n))
  dimnames(F_scores) <- list(nodes, classes)

  predictions <- .hl_score_predictions(F_scores, lab, normalization)

  structure(
    list(predictions = predictions, classes = classes, scores = F_scores,
         xi = xi, type = type, normalization = normalization,
         n_labeled = sum(!is.na(lab)), n_nodes = n,
         params = list(edge_weights = sim$w, sparse = TRUE)),
    class = "net_hg_transduction"
  )
}

# Sparse structural measures (nodes/edges/summary); the pairwise tables are
# guarded, since they are quadratic in the hyperedge count. Every value uses
# the dense engine's definition (.hg_measures_fit() and its shared
# .hg_density() / .hg_pairwise_participation()), so the two storages agree
# on every graph, including isolated vertices and empty hyperedges.
.thg_sparse_measures <- function(hg, what) {
  incidence <- hg$incidence
  membership <- (incidence > 0) * 1
  sizes <- as.numeric(Matrix::colSums(membership))
  n <- hg$n_nodes
  if (identical(what, "nodes")) {
    # .thg_general_triplet() reads every stored cell, whatever packed
    # storage the Matrix uses
    triplet <- .thg_general_triplet(membership)
    # an isolated vertex has no hyperedge, so its largest one is size 0
    max_size <- numeric(n)
    if (length(triplet@i)) {
      by_node <- tapply(sizes[triplet@j + 1L], triplet@i + 1L, max)
      max_size[as.integer(names(by_node))] <- as.numeric(by_node)
    }
    co <- .thg_general_triplet(Matrix::tcrossprod(membership))
    off_diagonal <- co@i != co@j & co@x > 0
    # engine definition: strength(v) = sum of the SIZES of v's edges
    return(data.frame(
      node = hg$nodes,
      hyperdegree = as.integer(Matrix::rowSums(membership)),
      strength = as.numeric(membership %*% sizes),
      max_edge_size = as.integer(max_size),
      n_neighbors = tabulate(co@i[off_diagonal] + 1L, nbins = n),
      row.names = NULL
    ))
  }
  if (identical(what, "edges")) {
    return(data.frame(edge = (colnames(incidence) %||% character(0)), size = as.integer(sizes),
                      row.names = NULL))
  }
  if (identical(what, "overlap")) {
    if (hg$n_hyperedges > 2000L) {
      stop(errorCondition(
        sprintf(
          "the overlap table is quadratic in hyperedges (%d here); compute it on a subset",
          hg$n_hyperedges
        ),
        class = "hypergraphs_sparse_too_large", call = NULL
      ))
    }
    co <- as.matrix(Matrix::crossprod(membership))
    pair <- which(upper.tri(co), arr.ind = TRUE)
    s1 <- sizes[pair[, "row"]]
    s2 <- sizes[pair[, "col"]]
    ov <- co[pair]
    size_min <- pmin(s1, s2)
    size_union <- s1 + s2 - ov
    # the dense engine scores a pair with an empty hyperedge as 0, not 0/0
    return(data.frame(
      edge_1 = (colnames(incidence) %||% character(0))[pair[, "row"]],
      edge_2 = (colnames(incidence) %||% character(0))[pair[, "col"]],
      overlap = as.numeric(ov),
      overlap_coefficient = as.numeric(ifelse(size_min > 0, ov / size_min, 0)),
      jaccard = as.numeric(ifelse(size_union > 0, ov / size_union, 0)),
      row.names = NULL
    ))
  }
  # summary; pairwise participation only while the vertex count keeps the
  # co-membership crossprod affordable
  participation <- if (n <= 5000L) {
    co <- .thg_general_triplet(Matrix::tcrossprod(membership))
    .hg_pairwise_participation(sum(co@i < co@j & co@x > 0), n)
  } else {
    NA_real_
  }
  .hg_summary_row(n, hg$n_hyperedges, .hg_density(sizes, n),
                  if (length(sizes)) mean(sizes) else NA_real_, participation)
}
