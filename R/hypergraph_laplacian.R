# ---- Hypergraph Laplacians, Spectral Clustering, Transduction ----------
#
# Zhou, Huang & Scholkopf (2007): normalized hypergraph Laplacian
#   L = I - D_v^{-1/2} H W D_e^{-1} H^T D_v^{-1/2}
# on the BINARY incidence pattern H with hyperedge weights w(e).
#
# Hayashi, Aksoy, Park & Park (2020): random-walk Laplacian with
# edge-dependent vertex weights (EDVW). The WEIGHTED incidence cells
# gamma_e(v) drive the walk (pick e ~ w(e), then v ~ gamma_e(v)); the
# non-reversible walk is symmetrized through its stationary distribution
# with Chung's (2005) directed Laplacian. With a binary incidence and unit
# hyperedge weights the two Laplacians coincide (the walk is reversible
# with pi ~ d(v)) - pinned by an invariant test.
#
# Reference implementation used as the equivalence oracle: HyperNetX
# `hypernetx/algorithms/clustering/laplacians_clustering.py` (PNNL;
# author-adjacent). Its hyperedge-weight default - the population standard
# deviation of the edge's vertex weights plus one - is reproduced here as
# `edge_weights = NULL` for `type = "random_walk"`.

#' Normalized hypergraph Laplacian
#'
#' Computes the normalized Laplacian of a hypergraph, either the classic
#' Zhou-Huang-Scholkopf form on the binary incidence pattern
#' (`type = "zhou"`) or the random-walk form with edge-dependent vertex
#' weights (`type = "random_walk"`), in which the weighted incidence cells
#' (e.g. the summed weights produced by [hypergraph_membership()]) determine
#' where a random walker lands inside a hyperedge, and the resulting
#' non-reversible walk is symmetrized through its stationary distribution
#' (Chung 2005). Both Laplacians are symmetric positive semi-definite with
#' eigenvalues in `[0, 2]`; for a binary incidence with unit hyperedge
#' weights they coincide.
#'
#' @param hg A `net_hg` from [hypergraph_cliques()] or
#'   [hypergraph_membership()], dense or sparse (`sparse = TRUE`). Must be
#'   connected and have at least one hyperedge. Empty hyperedges (which
#'   [random_hypergraph()] can produce) contribute nothing.
#' @param type Character. `"zhou"` (default) for the Zhou et al. (2007)
#'   normalized Laplacian on the binary incidence pattern, or
#'   `"random_walk"` for the Hayashi et al. (2020) EDVW random-walk
#'   Laplacian on the weighted incidence.
#' @param edge_weights A single positive number (recycled) or a numeric vector of positive hyperedge weights
#'   (length `hg$n_hyperedges`), or `NULL` for the default. Hypergraphs
#'   built by [hypergraph_window()] default to their window counts (for
#'   both types). Otherwise the default is type-specific: unit weights for
#'   `"zhou"`; for `"random_walk"` the Hayashi et al. heuristic - the
#'   population standard deviation of each hyperedge's (non-zero) vertex
#'   weights plus one - which reduces to unit weights on a binary
#'   incidence.
#'
#' @return A symmetric `n_nodes` x `n_nodes` numeric matrix (node names as
#'   dimnames) with attributes `type` (the Laplacian type),
#'   `pi` (named stationary distribution of the underlying random walk)
#'   and `edge_weights` (the hyperedge weights, one per hyperedge; an empty
#'   hyperedge's default weight is 1 and unused). For a sparse hypergraph
#'   the matrix is a sparse symmetric `Matrix` (class `dsCMatrix`) with the
#'   same dimnames and attributes, and the random-walk stationary
#'   distribution is found by power iteration rather than a dense
#'   eigendecomposition. A disconnected hypergraph raises
#'   `hypergraphs_hypergraph_disconnected`.
#'
#' @references
#' Zhou, D., Huang, J., & Scholkopf, B. (2007). Learning with hypergraphs:
#' Clustering, classification, and embedding. \emph{NeurIPS 19}.
#' \doi{10.7551/mitpress/7503.003.0205}
#'
#' Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
#' random walks, Laplacians, and clustering. \emph{CIKM 2020}, 495-504.
#' \doi{10.1145/3340531.3412034}
#'
#' Chung, F. (2005). Laplacians and the Cheeger inequality for directed
#' graphs. \emph{Annals of Combinatorics}, 9(1), 1-19.
#'
#' @examples
#' events <- data.frame(
#'   person = c("a", "b", "c", "a", "b", "d", "c", "d", "e", "e", "a"),
#'   meeting = c("m1", "m1", "m1", "m2", "m2", "m2", "m3", "m3", "m3",
#'               "m4", "m4"),
#'   hours = c(2, 1, 1, 3, 2, 1, 2, 2, 4, 1, 1)
#' )
#' hg <- hypergraph_membership(events, node = "person", hyperedge = "meeting",
#'                        weight = "hours")
#' L <- hg_laplacian(hg, type = "random_walk")
#' round(L, 3)
#'
#' @export
hg_laplacian <- function(hg,
                                 type = c("zhou", "random_walk"),
                                 edge_weights = NULL) {
  type <- match.arg(type)
  .hl_validate_hg(hg)
  parts <- .hl_build(hg, type = type, edge_weights = edge_weights)
  L <- parts$L
  attr(L, "type") <- type
  attr(L, "pi") <- parts$pi
  attr(L, "edge_weights") <- parts$w
  L
}

#' Spectral or symmetric-NMF clustering of hypergraph vertices
#'
#' Partitions the nodes of a hypergraph into `k` clusters with either of
#' Hayashi et al.'s (2020) representative-digraph algorithms. `algorithm =
#' "spectral"` (RDC-Spec) row-normalizes the `k` smallest Laplacian
#' eigenvectors and applies k-means. `algorithm = "symnmf"` (RDC-Sym)
#' computes a rank-`k` non-negative factorization `T ~= U U'` of the
#' normalized similarity `T = I - L`, then assigns each vertex to the
#' largest entry in its row of `U`, exactly as Algorithm 2 specifies.
#' With `type = "random_walk"` and a weighted
#' incidence (e.g. from [hypergraph_membership()] with `weight =`), the
#' edge-dependent vertex weights genuinely change the partition - with
#' edge-independent weights the walk collapses to a graph random walk
#' (Chitra & Raphael 2019).
#'
#' Both solvers are stochastic: `nstart` initializations are used and a
#' `seed` fixes the result. Report stability across seeds for consequential
#' results.
#'
#' @param hg A connected `net_hg`.
#' @param k Integer number of clusters, `2 <= k <= n_nodes - 1`.
#' @param type,edge_weights Passed to [hg_laplacian()].
#' @param algorithm Character. `"spectral"` (default; RDC-Spec) or
#'   `"symnmf"` (RDC-Sym).
#' @param nstart Integer. Random restarts (default 25).
#' @param seed Optional integer seed for initialization.
#' @param max_iter Maximum multiplicative-update iterations for
#'   `algorithm = "symnmf"`.
#' @param tol Relative objective tolerance for `algorithm = "symnmf"`.
#'
#' @return An object of class `net_hg_cluster`: a list with
#'   `$clusters` (data.frame, one row per node: `node`, `cluster` - labels
#'   `"Cluster 1"`, `"Cluster 2"`, ... ordered by first appearance),
#'   `$embedding` (node x k row-normalized spectral embedding used by
#'   k-means, dims `dim1..dimk`), `$k`, `$type`, `$eigenvalues` (full
#'   Laplacian spectrum, increasing), `$eigengap` (gap after the k-th
#'   eigenvalue), `$sizes` (data.frame `cluster`/`size`), `$pi`
#'   (stationary distribution) and `$params`. Has `print`, `summary`,
#'   `plot` and `hg_get()` methods; `hg_get()` returns one row
#'   per node with `node`, `cluster`, the stationary probability `pi`, and
#'   the embedding coordinates.
#'
#' @references
#' Hayashi, K., Aksoy, S. G., Park, C. H., & Park, H. (2020). Hypergraph
#' random walks, Laplacians, and clustering. \emph{CIKM 2020}, 495-504.
#' \doi{10.1145/3340531.3412034}
#'
#' Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
#' edge-dependent vertex weights. \emph{ICML 2019}.
#'
#' @noRd
.hg_cluster_fit <- function(hg, k,
                               type = c("zhou", "random_walk"),
                               edge_weights = NULL,
                               nstart = 25L,
                               seed = NULL,
                               algorithm = c("spectral", "symnmf"),
                               max_iter = 500L,
                               tol = 1e-6,
                               parallel = FALSE,
                               n_cores = 2L) {
  type <- match.arg(type)
  algorithm <- match.arg(algorithm)
  .hl_validate_hg(hg)
  .hl_require_dense(hg, "the dense clustering engine")
  n <- hg$n_nodes
  k <- .hl_check_k(k, n)
  nstart <- .ho_check_count(nstart, "nstart")
  max_iter <- .ho_check_count(max_iter, "max_iter")
  tol <- .hg_check_tol(tol)
  if (!is.null(seed)) .ho_local_seed(seed)

  parts <- .hl_build(hg, type = type, edge_weights = edge_weights)
  eig <- eigen((parts$L + t(parts$L)) / 2, symmetric = TRUE)
  # eigen() returns decreasing order; take the k SMALLEST, increasing
  ord <- rev(seq_len(n))
  values <- eig$values[ord]
  if (algorithm == "spectral") {
    .hl_check_eigengap(values, k)
    U <- eig$vectors[, ord[seq_len(k)], drop = FALSE]
    # Row-normalize the spectral embedding to unit length (zero rows kept)
    row_norm <- sqrt(rowSums(U^2))
    nz <- row_norm > 0
    U[nz, ] <- U[nz, , drop = FALSE] / row_norm[nz]
    km <- .ho_kmeans(U, k, nstart = as.integer(nstart), iter.max = 100L)
    assignment <- km$cluster
    diagnostics <- list(tot_withinss = km$tot.withinss)
  } else {
    T <- diag(n) - parts$L
    # T is non-negative analytically; remove only floating-point undershoot.
    if (min(T) < -1e-10) {
      stop("`I - L` has negative entries and cannot be factorized by SymNMF.",
           call. = FALSE)
    }
    T <- pmax((T + t(T)) / 2, 0)
    fit <- .hl_symnmf(T, k = k, nstart = as.integer(nstart), seed = seed,
                      max_iter = as.integer(max_iter), tol = tol,
                      parallel = parallel, n_cores = n_cores)
    U <- fit$factor
    assignment <- max.col(U, ties.method = "first")
    diagnostics <- fit[c("objective", "objective_history", "iterations",
                         "converged", "restart")]
  }

  # Deterministic labels: "Cluster 1" = first node's cluster, etc.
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
      clusters    = clusters,
      embedding   = U,
      k           = k,
      type        = type,
      algorithm   = algorithm,
      eigenvalues = values,
      eigengap    = if (k < n) values[k + 1L] - values[k] else NA_real_,
      sizes       = sizes,
      pi          = parts$pi,
      n_nodes     = n,
      n_hyperedges = hg$n_hyperedges,
      params = c(list(edge_weights = parts$w, nstart = as.integer(nstart),
                      seed = seed, max_iter = as.integer(max_iter), tol = tol),
                 diagnostics)
    ),
    class = "net_hg_cluster"
  )
}

#' Transductive label spreading on a hypergraph
#'
#' Semi-supervised classification of hypergraph nodes by the regularization
#' framework of Zhou et al. (2007): given labels for a subset of nodes, the
#' scores `F = (1 - xi) * (I - xi * S)^{-1} Y` spread the labels over the
#' hypergraph, where `S = I - L` is the normalized similarity operator of
#' the chosen Laplacian and `Y` is the label indicator matrix. Each node is
#' assigned the class with the highest score. This is the non-neural
#' ancestor of hypergraph-attention text classifiers: with documents as
#' hyperedges over words (or vice versa) it classifies unlabeled nodes from
#' a handful of labeled ones.
#'
#' @param hg A connected `net_hg`.
#' @param labels Node labels. Either a named vector (names = node names,
#'   values = class labels) covering a subset of nodes, or a full-length
#'   vector aligned with `hg$nodes` with `NA` for unlabeled nodes. At least
#'   two distinct classes must be labeled.
#' @param xi Numeric in `(0, 1)`. Spreading coefficient (default `0.99`);
#'   larger values weight the hypergraph structure more relative to the
#'   initial labels.
#' @param type,edge_weights Passed to [hg_laplacian()].
#' @param normalization Decision rule applied to the score matrix before
#'   the argmax. `"none"` (default) is the raw Zhou (2007) rule.
#'   `"class_mass"` divides each class column by its total spread mass
#'   (class-mass normalization, Zhu et al. 2003) before the argmax; use it
#'   when the labeled seeds are class-imbalanced, where the raw rule can
#'   collapse every prediction onto the majority class.
#'
#' @return An object of class `net_hg_transduction`: a list with
#'   `$predictions` (data.frame, one row per node: `node`, `label` (given,
#'   `NA` if unlabeled), `predicted`, `score` (winning class score),
#'   `margin` (winning minus runner-up score)), `$classes`, `$scores`
#'   (node x class score matrix), `$xi`, `$type`, `$normalization`,
#'   `$n_labeled` and `$params`. Has `print`, `summary`, `plot` and `hg_get()` methods;
#'   `hg_get(x, what = "scores")` returns the tidy long score table.
#'
#' @references
#' Zhou, D., Huang, J., & Scholkopf, B. (2007). Learning with hypergraphs:
#' Clustering, classification, and embedding. \emph{NeurIPS 19}.
#' \doi{10.7551/mitpress/7503.003.0205}
#'
#' Zhu, X., Ghahramani, Z., & Lafferty, J. (2003). Semi-supervised learning
#' using Gaussian fields and harmonic functions. \emph{ICML 20}.
#'
#' @noRd
.hg_transduction_fit <- function(hg, labels, xi = 0.99,
                                    type = c("zhou", "random_walk"),
                                    edge_weights = NULL,
                                    normalization = c("none", "class_mass")) {
  type <- match.arg(type)
  normalization <- match.arg(normalization)
  .hl_validate_hg(hg)
  .hl_require_dense(hg, "the dense transduction engine")
  .hl_check_xi(xi)
  n <- hg$n_nodes
  nodes <- hg$nodes
  lab <- .hl_full_labels(labels, nodes, hg)
  classes <- .ho_sort(unique(lab[!is.na(lab)]))

  parts <- .hl_build(hg, type = type, edge_weights = edge_weights)
  S <- diag(n) - (parts$L + t(parts$L)) / 2
  Y <- vapply(classes, function(cl) as.numeric(!is.na(lab) & lab == cl),
              numeric(n))
  F_scores <- (1 - xi) * solve(diag(n) - xi * S, Y)
  dimnames(F_scores) <- list(nodes, classes)

  predictions <- .hl_score_predictions(F_scores, lab, normalization)

  structure(
    list(
      predictions = predictions,
      classes     = classes,
      scores      = F_scores,
      xi          = xi,
      type        = type,
      normalization = normalization,
      n_labeled   = sum(!is.na(lab)),
      n_nodes     = n,
      params      = list(edge_weights = parts$w)
    ),
    class = "net_hg_transduction"
  )
}

# ---- Internal machinery -------------------------------------------------

# The spreading coefficient of the transduction engines: one number in
# (0, 1). Shared by .hg_transduction_fit() and .thg_sparse_transduction().
.hl_check_xi <- function(xi) {
  xi <- .ho_check_number(xi, "xi", min = 0, max = 1)
  if (!(xi > 0 && xi < 1)) .ho_input_error("`xi` must be strictly between 0 and 1")
  xi
}

# `labels` as one character label per node (NA = unlabelled), from a named
# vector over (a subset of) the nodes or an unnamed vector aligned with
# them; at least two distinct classes must be labelled. Shared by the dense
# and sparse transduction engines.
.hl_full_labels <- function(labels, nodes, hg) {
  n <- length(nodes)
  lab <- if (!is.null(names(labels))) {
    labels <- .thg_known_assignment(labels, nodes, hg, arg = "labels")
    full <- rep(NA_character_, n)
    full[match(names(labels), nodes)] <- as.character(labels)
    full
  } else {
    if (length(labels) != n) {
      .ho_input_error(sprintf(paste0(
        "Unnamed `labels` must have length n_nodes (= %d), got %d."),
        n, length(labels)))
    }
    as.character(labels)
  }
  if (length(unique(lab[!is.na(lab)])) < 2L) {
    .ho_input_error("`labels` must contain at least two distinct classes.")
  }
  lab
}

# Decision rule on a node x class score matrix. "none" is the Zhou (2007)
# argmax on the raw spread scores; "class_mass" first divides each class
# column by its total spread mass (class-mass normalization, Zhu et al.
# 2003), which prevents an imbalanced seed set from collapsing every
# prediction onto the majority class. `score` and `margin` are reported on
# the matrix the argmax actually used. Shared by .hg_transduction_fit()
# and its sparse counterpart.
.hl_score_predictions <- function(F_scores, lab, normalization) {
  decision <- if (identical(normalization, "class_mass")) {
    mass <- colSums(F_scores)
    if (any(mass <= 0)) {
      stop(errorCondition(
        "a class received zero total spread mass; class_mass normalization is undefined",
        class = "hypergraphs_bad_input", call = NULL
      ))
    }
    sweep(F_scores, 2L, mass, "/")
  } else {
    F_scores
  }
  n <- nrow(F_scores)
  classes <- colnames(F_scores)
  win <- max.col(decision, ties.method = "first")
  score <- decision[cbind(seq_len(n), win)]
  runner <- vapply(seq_len(n), function(i) {
    max(decision[i, -win[i]])
  }, numeric(1L))
  data.frame(
    node      = rownames(F_scores),
    label     = lab,
    predicted = classes[win],
    score     = score,
    margin    = score - runner,
    stringsAsFactors = FALSE
  )
}

#' Validate a net_hg for spectral work (connected, non-degenerate)
#' @noRd
.hl_validate_hg <- function(hg) {
  .thg_check_hg(hg)
  if (hg$n_nodes < 2L) .ho_input_error("`hg` must have at least 2 nodes")
  if (hg$n_hyperedges < 1L) {
    .ho_input_error("`hg` must have at least 1 hyperedge")
  }
  if (!.hl_connected(hg)) {
    stop(errorCondition(
      paste0("The hypergraph is not connected; the random walk has no ",
             "unique stationary distribution. Analyze components ",
             "separately."),
      class = "hypergraphs_hypergraph_disconnected", call = NULL
    ))
  }
  invisible(TRUE)
}

#' Connectivity of a dense or sparse net_hg (the sparse search never forms
#' the node co-membership matrix). A graph with at most one node is
#' connected.
#' @noRd
.hl_connected <- function(hg) {
  if (nrow(hg$incidence) <= 1L) return(TRUE)
  if (.thg_is_sparse(hg)) {
    return(.thg_sparse_connected((hg$incidence > 0) * 1))
  }
  .hl_is_connected(hg$incidence > 0)
}

#' Connectivity of the hypergraph via BFS on the node co-membership graph
#' @noRd
.hl_is_connected <- function(pattern) {
  n <- nrow(pattern)
  if (n == 1L) return(TRUE)
  adj <- tcrossprod(pattern * 1.0) > 0
  reached <- c(TRUE, rep(FALSE, n - 1L))
  # BFS frontier expansion; bounded by n iterations (diameter <= n - 1)
  repeat {
    nxt <- reached | (as.vector(adj %*% reached) > 0)
    if (identical(nxt, reached)) break
    reached <- nxt
  }
  all(reached)
}

#' Population standard deviation (ddof = 0, numpy convention)
#' @noRd
.hl_pop_sd <- function(x) {
  centred <- x - mean(x)
  scale <- max(abs(centred))
  if (scale == 0) return(0)
  scale * sqrt(mean((centred / scale)^2))
}

#' Build Laplacian + stationary distribution + edge weights for a type
#'
#' Works on a dense incidence (base matrices throughout) and on a sparse
#' one (Matrix algebra throughout, returning a symmetric sparse Laplacian;
#' the stationary distribution of the random-walk type then comes from
#' power iteration on the sparse transition matrix instead of a dense
#' eigendecomposition). Empty hyperedges carry no walk and no Laplacian
#' term: they are left out of the algebra, while `w` keeps one weight per
#' hyperedge, aligned with the incidence columns.
#' @return list(L, pi, w)
#' @noRd
.hl_build <- function(hg, type, edge_weights) {
  gamma <- hg$incidence * 1.0
  sparse <- methods::is(gamma, "Matrix")
  n <- nrow(gamma)
  m <- ncol(gamma)
  nodes <- rownames(gamma) %||% hg$nodes
  identity <- if (sparse) Matrix::Diagonal(n) else diag(n)

  edge_weights <- .hl_check_edge_weights(edge_weights, m)

  if (type == "zhou") {
    # Binary incidence pattern; default hyperedge weights are the window
    # counts when present (hypergraph_window), else unit
    w <- as.numeric(edge_weights %||% hg$window_counts %||% rep(1, m))
    keep <- .hl_nonempty(gamma)
    pattern <- (gamma[, keep, drop = FALSE] > 0) * 1.0
    w_keep <- w[keep]
    delta_e <- Matrix::colSums(pattern)
    d_v <- as.numeric(pattern %*% w_keep)
    Hs <- pattern / sqrt(d_v)
    Theta <- Hs %*% ((w_keep / delta_e) * Matrix::t(Hs))
    L <- identity - (Theta + Matrix::t(Theta)) / 2
    pi_v <- d_v / sum(d_v)
  } else {
    # Hayashi EDVW random walk on the weighted incidence; the transition
    # matrix is shared with .hg_centrality_fit(type = "pagerank")
    rw <- .hl_rw_transition(hg, edge_weights)
    w <- rw$w
    P <- rw$P

    if (sparse) {
      # Stationary distribution by power iteration on the left action
      # (the walk has self-loops, so it is aperiodic), never densifying P
      pi_v <- .thg_sparse_stationary(list(
        left = \(v) as.numeric(Matrix::crossprod(P, v)), d_v = rw$d_v
      ))
    } else {
      # Stationary distribution: dominant left eigenvector of P
      eg <- eigen(t(P))
      lead <- which.max(Mod(eg$values))
      pi_v <- Re(eg$vectors[, lead])
      pi_v <- pi_v / sum(pi_v)
    }
    if (min(pi_v) < -1e-8) {
      stop("Stationary distribution has negative mass; the walk appears ",
           "reducible despite the connectivity check.", call. = FALSE)
    }
    pi_v <- pmax(pi_v, 0)
    pi_v <- pi_v / sum(pi_v)

    # Chung (2005) directed Laplacian, symmetrized via pi
    G <- (P * sqrt(pi_v))                       # scale rows by sqrt(pi)
    G <- .hl_scale_cols(G, sqrt(pi_v), "/")     # scale cols by 1/sqrt(pi)
    L <- identity - (G + Matrix::t(G)) / 2
  }

  if (sparse) L <- Matrix::forceSymmetric(L)
  dimnames(L) <- list(nodes, nodes)
  names(pi_v) <- nodes
  list(L = L, pi = pi_v, w = w)
}

#' Columns of an incidence with at least one member (empty hyperedges are
#' allowed by the random generators and carry nothing).
#' @noRd
.hl_nonempty <- function(incidence) {
  as.logical(Matrix::colSums(incidence != 0) > 0)
}

#' Scale the columns of a dense or sparse matrix by `s` (`op = "*"`) or by
#' `1 / s` (`op = "/"`); the dense branch is base `sweep()`.
#' @noRd
.hl_scale_cols <- function(x, s, op = c("*", "/")) {
  op <- match.arg(op)
  if (methods::is(x, "Matrix")) {
    return(x %*% Matrix::Diagonal(x = if (op == "*") s else 1 / s))
  }
  sweep(x, 2L, s, op)
}

#' Hayashi et al. default hyperedge weights: the population standard
#' deviation of each hyperedge's non-zero vertex weights, plus one. An empty
#' hyperedge has no dispersion and gets 1; it carries no walk either way.
#' @noRd
.hl_default_edge_weights <- function(gamma) {
  if (methods::is(gamma, "Matrix")) {
    w <- .thg_sparse_edge_weights(gamma)
    w[!.hl_nonempty(gamma)] <- 1
    return(w)
  }
  vapply(seq_len(ncol(gamma)), function(j) {
    x <- gamma[gamma[, j] > 0, j]
    if (length(x)) .hl_pop_sd(x) + 1 else 1
  }, numeric(1L))
}

#' EDVW random-walk transition matrix of a net_hg
#'
#' `P[v, u] = sum_e w(e) 1[v in e] / d(v) * gamma_e(u) / delta(e)`
#' (Chitra & Raphael 2019; Hayashi et al. 2020). Shared by .hl_build's
#' random_walk branch and hg_centrality(type = "pagerank").
#' Default hyperedge weights: window counts when present
#' (hypergraph_window), else the Hayashi dispersion heuristic. Empty
#' hyperedges are left out of the walk (a walker can never pick them) while
#' `w` keeps one weight per hyperedge. Rows of nodes that sit in no
#' hyperedge (d_v = 0) come back NaN; callers that tolerate such nodes
#' (PageRank teleportation) must replace them. Dense or sparse incidence.
#'
#' @param hg A `net_hg`.
#' @param edge_weights NULL or positive numeric vector, one per hyperedge.
#' @return list(P, w, d_v, nodes).
#' @noRd
.hl_rw_transition <- function(hg, edge_weights = NULL) {
  gamma <- hg$incidence * 1.0
  m <- ncol(gamma)
  edge_weights <- .hl_check_edge_weights(edge_weights, m)
  w <- as.numeric(edge_weights %||% hg$window_counts %||%
                    .hl_default_edge_weights(gamma))
  keep <- .hl_nonempty(gamma)
  gamma_keep <- gamma[, keep, drop = FALSE]
  pattern <- (gamma_keep > 0) * 1.0
  w_keep <- w[keep]
  delta_e <- Matrix::colSums(gamma_keep)
  d_v <- as.numeric(pattern %*% w_keep)
  A <- .hl_scale_cols(pattern, w_keep) / d_v  # A[v,e] = w(e) 1[v in e]/d(v)
  B <- Matrix::t(gamma_keep) / delta_e               # B[e,u] = gamma_e(u)/delta(e)
  list(P = A %*% B, w = w, d_v = d_v,
       nodes = rownames(gamma) %||% hg$nodes)
}

#' Refuse a sparse hypergraph in an engine that factorizes or inverts the
#' dense n x n operator (the public verbs route sparse input to the
#' operator-based engines in hypergraph_sparse.R instead).
#' @noRd
.hl_require_dense <- function(hg, what) {
  if (.thg_is_sparse(hg)) {
    stop(errorCondition(
      sprintf("%s needs the dense representation; rebuild with `sparse = FALSE`",
              what),
      class = "hypergraphs_sparse_unsupported", call = NULL
    ))
  }
  invisible(TRUE)
}

# Spectral clustering embeds the nodes in the eigenvectors of the k
# smallest Laplacian eigenvalues. When the k-th and (k + 1)-th coincide the
# k-dimensional eigenspace is not unique, any basis of the tied space is
# equally valid, and the partition depends on the one the solver returned
# (the dense and sparse solvers return different ones): the spectrum does
# not identify k clusters (von Luxburg 2007, section 8.3). `values` are the
# Laplacian eigenvalues in increasing order; nothing is checked when the
# (k + 1)-th was not computed.
.hl_check_eigengap <- function(values, k) {
  if (length(values) <= k) return(invisible(NULL))
  gap <- values[[k + 1L]] - values[[k]]
  if (gap < sqrt(.Machine$double.eps) * max(1, abs(values[[k]]))) {
    warning(warningCondition(sprintf(paste0(
      "eigenvalues %d and %d of the Laplacian coincide (%.6g), so the ",
      "spectrum does not identify %d clusters and the partition depends on ",
      "the eigensolver; choose a k with a gap after it (what = ",
      "\"eigenvalues\")"), k, k + 1L, values[[k]], k),
      class = "hypergraphs_tied_spectrum", call = NULL))
  }
  invisible(NULL)
}

#' Validate a cluster count: one whole number from 2 to n_nodes - 1
#' @noRd
.hl_check_k <- function(k, n) {
  # whole-number check first, so an out-of-range whole k gets the range
  k <- .ho_check_count(k, "k", min = -.Machine$integer.max)
  if (k < 2L || k > n - 1L) {
    .ho_input_error(sprintf(
      "`k` must be between 2 and n_nodes - 1 (= %d), got %d.", n - 1L, k
    ))
  }
  k
}

#' Validate edge_weights; a positive scalar recycles to all hyperedges
#' @noRd
.hl_check_edge_weights <- function(edge_weights, m) {
  if (is.null(edge_weights)) return(NULL)
  ok <- is.numeric(edge_weights) && !is.factor(edge_weights) &&
    (length(edge_weights) == 1L || length(edge_weights) == m) &&
    all(is.finite(edge_weights)) && all(edge_weights > 0)
  if (!ok) {
    .ho_input_error(sprintf(paste0(
      "`edge_weights` must be positive finite numbers, one or one per ",
      "hyperedge (%d)"), m))
  }
  if (length(edge_weights) == 1L) {
    edge_weights <- rep(as.numeric(edge_weights), m)
  }
  edge_weights
}

# ---- S3: net_hg_cluster ----------------------------------------

#' Print method for net_hg_cluster
#'
#' @param x A `net_hg_cluster` object.
#' @param ... Additional arguments (ignored).
#' @return The input object, invisibly.
#' @noRd
#' @export
print.net_hg_cluster <- function(x, ...) {
  algorithm <- x$algorithm %||% "spectral"
  label <- switch(algorithm, spectral = "RDC-Spec spectral",
                  symnmf = "RDC-Sym symmetric-NMF", algorithm)
  cat("Hypergraph ", label, " clustering (", x$type, " Laplacian)\n",
      sep = "")
  cat(sprintf("  Nodes: %d | Hyperedges: %d | k: %d\n",
              x$n_nodes, x$n_hyperedges, x$k))
  cat(sprintf("  Cluster sizes: %s\n",
              paste(sprintf("%s = %d", x$sizes$cluster, x$sizes$size),
                    collapse = ", ")))
  if (!identical(algorithm, "spectral")) {
    cat(sprintf("  Objective: %.6g | Iterations: %d | Converged: %s\n",
                x$params$objective, x$params$iterations,
                if (isTRUE(x$params$converged)) "yes" else "no"))
  } else {
    cat(sprintf("  Eigengap after k: %.4f\n", x$eigengap))
  }
  invisible(x)
}

#' Summary method for net_hg_cluster
#'
#' @param object A `net_hg_cluster` object.
#' @param ... Additional arguments (ignored).
#' @return A data.frame, one row per cluster: `cluster`, `size`, `share`.
#'   Returned **invisibly**: `summary(x)` prints the summary and nothing
#'   else; assign the result to keep the table.
#' @noRd
#' @export
summary.net_hg_cluster <- function(object, ...) {
  out <- object$sizes
  out$share <- out$size / sum(out$size)
  invisible(out)
}

#' Assignment table of a hypergraph clustering fit
#'
#' @param x A `net_hg_cluster` object.
#' @param what `"assignments"`, the only table.
#' @param ... Additional arguments (ignored).
#' @param top Integer or `NULL`. Return only the first `top` rows,
#'   applied after any filter and after `sort_by`, so `sort_by` and
#'   `top` compose. Default `NULL` returns every row.
#' @return The tidy assignment table: one row per node, columns `node`,
#'   `cluster`, `pi` (stationary probability of the node under the
#'   Laplacian's random walk) and the spectral-embedding or NMF-factor coordinates
#'   `dim1..dimk`.
#' @noRd
#' @export
hg_get.net_hg_cluster <- function(x, what = "assignments", ..., top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_cluster`")
  .ho_match_what(what, "assignments")
  out <- x$clusters
  out$pi <- as.numeric(x$pi)
  .ho_top(cbind(out, as.data.frame(x$embedding), row.names = NULL), top)
}

#' Plot method for net_hg_cluster
#'
#' Two diagnostic panels. `"spectrum"`: scree plot of the Laplacian
#' spectrum with the k used for clustering marked - the eigengap after k
#' supports (or questions) the choice of k. `"embedding"`: the nodes in
#' the first two spectral-embedding dimensions, labelled, coloured and
#' shaped by cluster, sized by stationary probability - the geometry
#' k-means actually clustered. `"both"` (default) arranges the two side
#' by side (via gridExtra when available, base grid viewports otherwise).
#'
#' @param x A `net_hg_cluster` object.
#' @param what Character. `"both"` (default), `"spectrum"`, or
#'   `"embedding"`.
#' @param n_values Integer. How many smallest eigenvalues to show in the
#'   spectrum panel (default: `min(3 * k, n_nodes)`).
#' @param ... Additional arguments (ignored).
#' @return For `"spectrum"`/`"embedding"`, the ggplot object. For
#'   `"both"`, the arranged gtable when gridExtra is installed (plotted on
#'   the current device), otherwise the two panels are plotted via grid
#'   viewports and the list of the two ggplots is returned invisibly.
#' @noRd
#' @export
plot.net_hg_cluster <- function(x,
                                        what = c("both", "spectrum",
                                                 "embedding"),
                                        n_values = NULL, ...) {
  what <- .ho_match_what(what)
  has_spectrum <- any(is.finite(x$eigenvalues))
  if (!has_spectrum && what == "spectrum") {
    .ho_input_error(paste0("This clustering objective has no Laplacian ",
                           "spectrum; use `what = \"embedding\"`."))
  }
  if (!has_spectrum && what == "both") what <- "embedding"
  okabe <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
             "#D55E00", "#CC79A7", "#999999", "#000000")

  # a sparse fit computes only the k + 1 smallest eigenvalues, so the
  # panel never asks for more than the fit holds
  n_show <- min(.ho_check_count(n_values %||% min(3L * x$k, x$n_nodes),
                                "n_values"),
                length(x$eigenvalues))
  df_s <- data.frame(
    index = seq_len(n_show),
    value = x$eigenvalues[seq_len(n_show)],
    used  = ifelse(seq_len(n_show) <= x$k, "used", "unused")
  )
  p_spec <- ggplot2::ggplot(df_s, ggplot2::aes(x = .data$index,
                                               y = .data$value,
                                               color = .data$used,
                                               shape = .data$used)) +
    ggplot2::geom_line(color = "#999999", linewidth = 0.4) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::geom_vline(xintercept = x$k + 0.5, linetype = "dashed",
                        color = "#999999") +
    ggplot2::scale_color_manual(
      values = c(used = "#0072B2", unused = "#E69F00")
    ) +
    ggplot2::scale_shape_manual(values = c(used = 16, unused = 17)) +
    ggplot2::labs(
      title = sprintf("Laplacian spectrum (k = %d)", x$k),
      subtitle = sprintf("Eigengap after k: %.4f", x$eigengap),
      x = "Eigenvalue index (increasing)", y = "Eigenvalue",
      color = NULL, shape = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
  if (what == "spectrum") return(p_spec)

  df_e <- hg_get(x)
  # Clusters actually realized (NMF can leave a requested cluster empty),
  # ordered by number so "Cluster 10" follows "Cluster 9". Beyond nine
  # clusters the Okabe-Ito colours recycle; the shapes recycle on a
  # different period (14), so no two of the first 126 clusters share both
  # colour and shape and colour is never the only cue.
  cluster_ids <- unique(df_e$cluster)
  cluster_ids <- cluster_ids[.ho_order(as.integer(sub("^Cluster ", "",
                                                  cluster_ids)))]
  df_e$cluster <- factor(df_e$cluster, levels = cluster_ids)
  n_clusters <- length(cluster_ids)
  shapes <- c(16, 17, 15, 18, 8, 7, 3, 4, 6, 0, 1, 2, 5, 14)
  p_emb <- ggplot2::ggplot(df_e, ggplot2::aes(x = .data$dim1,
                                              y = .data$dim2,
                                              color = .data$cluster,
                                              shape = .data$cluster)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$pi), alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = .data$node),
                       vjust = -1.1, size = 3.5, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = rep_len(okabe, n_clusters)) +
    ggplot2::scale_shape_manual(values = rep_len(shapes, n_clusters)) +
    ggplot2::scale_size_continuous(range = c(2, 6),
                                   guide = "none") +
    ggplot2::expand_limits(
      x = range(df_e$dim1) + c(-0.15, 0.15) * diff(range(df_e$dim1)),
      y = range(df_e$dim2) + c(-0.1, 0.25) * diff(range(df_e$dim2))
    ) +
    ggplot2::labs(
      title = switch(x$algorithm %||% "spectral",
                     spectral = "Spectral embedding (first two dimensions)",
                     symnmf = "SymNMF factors (first two dimensions)",
                     joint = "Joint-NMF vertex factors (first two dimensions)",
                     joint_symmetric = paste0(
                       "Joint-Symmetric-NMF vertex factors ",
                       "(first two dimensions)")),
      subtitle = "Point size = stationary probability of the node",
      x = "dim1", y = "dim2", color = NULL, shape = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
  if (what == "embedding") return(p_emb)

  if (requireNamespace("gridExtra", quietly = TRUE)) {
    return(gridExtra::grid.arrange(p_spec, p_emb, ncol = 2))
  }
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1L, 2L)))
  print(p_spec, vp = grid::viewport(layout.pos.row = 1L,
                                    layout.pos.col = 1L))
  print(p_emb, vp = grid::viewport(layout.pos.row = 1L,
                                   layout.pos.col = 2L))
  grid::popViewport()
  invisible(list(spectrum = p_spec, embedding = p_emb))
}

# ---- S3: net_hg_transduction -----------------------------------

#' Print method for net_hg_transduction
#'
#' @param x A `net_hg_transduction` object.
#' @param ... Additional arguments (ignored).
#' @return The input object, invisibly.
#' @noRd
#' @export
print.net_hg_transduction <- function(x, ...) {
  cat("Hypergraph transductive label spreading (", x$type,
      " Laplacian, xi = ", format(x$xi), ")\n", sep = "")
  tab <- table(x$predictions$predicted)
  cat(sprintf("  Nodes: %d (%d labeled) | Classes: %s\n",
              x$n_nodes, x$n_labeled, paste(x$classes, collapse = ", ")))
  cat(sprintf("  Predicted: %s\n",
              paste(sprintf("%s = %d", names(tab), as.integer(tab)),
                    collapse = ", ")))
  invisible(x)
}

#' Summary method for net_hg_transduction
#'
#' @param object A `net_hg_transduction` object.
#' @param ... Additional arguments (ignored).
#' @return A data.frame, one row per class: `class`, `n_labeled`,
#'   `n_predicted`, `mean_margin` (mean winning margin among the nodes
#'   predicted into the class).
#'   Returned **invisibly**: `summary(x)` prints the summary and nothing
#'   else; assign the result to keep the table.
#' @noRd
#' @export
summary.net_hg_transduction <- function(object, ...) {
  p <- object$predictions
  out <- do.call(rbind, lapply(object$classes, function(cl) {
    sel <- p$predicted == cl
    data.frame(
      class       = cl,
      n_labeled   = sum(!is.na(p$label) & p$label == cl),
      n_predicted = sum(sel),
      mean_margin = if (any(sel)) mean(p$margin[sel]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
  rownames(out) <- NULL
  invisible(out)
}

#' Tables of a hypergraph transduction fit
#'
#' @param x A `net_hg_transduction` object.
#' @param ... Additional arguments (ignored).
#' @param what Character. `"predictions"` (default) for the one-row-per-node
#'   table, `"scores"` for the tidy long score table (one row per node x
#'   class: `node`, `class`, `score`).
#' @param top Integer or `NULL`. Return only the first `top` rows,
#'   applied after any filter and after `sort_by`, so `sort_by` and
#'   `top` compose. Default `NULL` returns every row.
#' @return A data.frame as selected by `what`.
#' @noRd
#' @export
hg_get.net_hg_transduction <- function(
    x, what = c("predictions", "scores"), ..., top = NULL) {
  .ho_no_dots(..., .for = "hg_get() on a `net_hg_transduction`")
  what <- .ho_match_what(what)
  if (what == "predictions") return(.ho_top(x$predictions, top))
  .ho_top(data.frame(
    node  = rep(rownames(x$scores), times = ncol(x$scores)),
    class = rep(colnames(x$scores), each = nrow(x$scores)),
    score = as.vector(x$scores),
    stringsAsFactors = FALSE
  ), top)
}

#' Plot method for net_hg_transduction
#'
#' Heatmap of the full node-by-class score matrix: rows are nodes (grouped
#' by predicted class), columns are classes, tile shading and printed
#' values are the spreading scores. Seed nodes (given labels) carry a
#' black tile border, and each node's winning class is marked with a dot,
#' so agreement between seeds, scores, and decisions is visible in one
#' panel. Rows whose winning and runner-up scores are close (small
#' `margin`) are the assignments to distrust.
#'
#' @param x A `net_hg_transduction` object.
#' @param ... Additional arguments (ignored).
#' @return A ggplot object, invisibly printable.
#' @noRd
#' @export
plot.net_hg_transduction <- function(x, ...) {
  sc <- hg_get(x, what = "scores")
  p <- x$predictions
  sc$seeded <- !is.na(p$label[match(sc$node, p$node)]) &
    p$label[match(sc$node, p$node)] == sc$class
  sc$winner <- p$predicted[match(sc$node, p$node)] == sc$class
  # order rows by predicted class, then margin (most confident on top)
  ord <- p$node[.ho_order(p$predicted, -p$margin)]
  sc$node <- factor(sc$node, levels = rev(ord))

  ggplot2::ggplot(sc, ggplot2::aes(x = .data$class, y = .data$node)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$score),
                       color = "white", linewidth = 0.6) +
    ggplot2::geom_tile(
      data = sc[sc$seeded, , drop = FALSE],
      fill = NA, color = "#000000", linewidth = 1.1
    ) +
    ggplot2::geom_point(
      data = sc[sc$winner, , drop = FALSE],
      ggplot2::aes(x = .data$class, y = .data$node),
      shape = 21, size = 2.6, stroke = 0.9,
      fill = "white", color = "#D55E00",
      inherit.aes = FALSE
    ) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", .data$score)),
                       size = 3, vjust = -0.9) +
    ggplot2::scale_fill_gradient(low = "#FFFFFF", high = "#4A6FE3") +
    ggplot2::labs(
      title = "Transductive label spreading: score matrix",
      subtitle = sprintf(paste0("%d labeled of %d nodes, xi = %s. Black ",
                                "border = seed; dot = winning class."),
                         x$n_labeled, x$n_nodes, format(x$xi)),
      x = "Class", y = NULL, fill = "Score"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   panel.grid = ggplot2::element_blank())
}
