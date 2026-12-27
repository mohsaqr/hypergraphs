# ---- Tests for hg_laplacian / .hg_cluster_fit /
# ---- .hg_transduction_fit

# Two-community hypergraph with a bridge: {a,b,c} x2, {d,e,f} x2, {c,d}
.hl_planted <- function() {
  events <- data.frame(
    person = c("a", "b", "c", "a", "b", "c", "d", "e", "f",
               "d", "e", "f", "c", "d"),
    meeting = c("m1", "m1", "m1", "m2", "m2", "m2", "m3", "m3", "m3",
                "m4", "m4", "m4", "m5", "m5"),
    stringsAsFactors = FALSE
  )
  hypergraph_membership(events, node = "person", hyperedge = "meeting")
}

# Small weighted hypergraph (EDVW cells) - connected
.hl_weighted <- function() {
  events <- data.frame(
    person = c("a", "b", "c", "a", "b", "d", "c", "d", "e", "e", "a"),
    meeting = c("m1", "m1", "m1", "m2", "m2", "m2", "m3", "m3", "m3",
                "m4", "m4"),
    hours = c(2, 1, 1, 3, 2, 1, 2, 2, 4, 1, 1),
    stringsAsFactors = FALSE
  )
  hypergraph_membership(events, node = "person", hyperedge = "meeting",
                   weight = "hours")
}

# ---- formula: Zhou Theta by hand ----------------------------------------

test_that("zhou Laplacian equals the paper formula on a hand-computed case", {
  # The brute-force formula on random edge weights lives in
  # local_testing_and_equivalence/test-equiv-reference-random-2.R.
  # e1 = {a, b} (w 1, delta 2), e2 = {a, b, c} (w 2, delta 3);
  # d = (3, 3, 2). Theta_uv = sum_e w_e H_ue H_ve / delta_e / sqrt(d_u d_v):
  # Theta_aa = Theta_ab = Theta_bb = (1/2 + 2/3) / 3 = 7/18,
  # Theta_ac = Theta_bc = (2/3) / sqrt(6), Theta_cc = (2/3) / 2 = 1/3,
  # so L = I - Theta has 11/18, -7/18, -2 / (3 sqrt(6)) and 2/3.
  hg <- hypergraph_membership(
    data.frame(node = c("a", "b", "a", "b", "c"),
               edge = c("e1", "e1", "e2", "e2", "e2")),
    node = "node", hyperedge = "edge")
  off <- -2 / (3 * sqrt(6))
  hand <- matrix(c(11 / 18, -7 / 18, off,
                   -7 / 18, 11 / 18, off,
                   off, off, 2 / 3), 3L, byrow = TRUE,
                 dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  L <- hg_laplacian(hg, type = "zhou", edge_weights = c(1, 2))
  expect_equal(unclass(L), hand, ignore_attr = TRUE, tolerance = 1e-12)
})

test_that("random_walk Laplacian matches brute-force EDVW construction", {
  hg <- .hl_weighted()
  gamma <- hg$incidence * 1.0
  H <- (gamma > 0) * 1.0
  n <- nrow(gamma); m <- ncol(gamma)
  we <- apply(gamma, 2, function(col) {
    x <- col[col > 0]
    sqrt(mean((x - mean(x))^2)) + 1
  })
  delta_g <- colSums(gamma)
  d_v <- as.vector(H %*% we)
  P_bf <- outer(seq_len(n), seq_len(n), Vectorize(function(v, u) {
    sum(H[v, ] * we / d_v[v] * gamma[u, ] / delta_g)
  }))
  expect_equal(rowSums(P_bf), rep(1, n), tolerance = 1e-12)
  pi_bf <- Re(eigen(t(P_bf))$vectors[, 1])
  pi_bf <- pi_bf / sum(pi_bf)
  G <- diag(sqrt(pi_bf)) %*% P_bf %*% diag(1 / sqrt(pi_bf))
  L_bf <- diag(n) - (G + t(G)) / 2
  L <- hg_laplacian(hg, type = "random_walk")
  expect_equal(unclass(L), L_bf, ignore_attr = TRUE, tolerance = 1e-10)
  expect_equal(attr(L, "edge_weights"), we, ignore_attr = TRUE)
})

# ---- invariants --------------------------------------------------------

test_that("both Laplacians are symmetric PSD with spectrum in [0, 2]", {
  for (hg in list(.hl_planted(), .hl_weighted())) {
    for (type in c("zhou", "random_walk")) {
      L <- hg_laplacian(hg, type = type)
      expect_true(isSymmetric(unclass(L)))
      ev <- eigen(unclass(L), symmetric = TRUE, only.values = TRUE)$values
      expect_gte(min(ev), -1e-10)
      expect_lte(max(ev), 2 + 1e-10)
      expect_lt(abs(min(ev)), 1e-10)  # connected: smallest eigenvalue 0
      pi_v <- attr(L, "pi")
      expect_equal(sum(pi_v), 1, tolerance = 1e-10)
      expect_true(all(pi_v > 0))
    }
  }
})

test_that("binary incidence + unit weights: zhou == random_walk", {
  hg <- .hl_planted()
  Lz <- hg_laplacian(hg, type = "zhou")
  Lrw <- hg_laplacian(hg, type = "random_walk")
  expect_equal(unclass(Lz), unclass(Lrw), ignore_attr = TRUE,
               tolerance = 1e-10)
})

test_that("Laplacian is permutation-equivariant in the node order", {
  hg <- .hl_weighted()
  set.seed(3)
  perm <- sample(hg$n_nodes)
  hg2 <- hg
  hg2$incidence <- hg$incidence[perm, , drop = FALSE]
  hg2$nodes <- hg$nodes[perm]
  laplacian_original <- hg_laplacian(hg, type = "random_walk")
  L1 <- unclass(laplacian_original)
  laplacian_permuted <- hg_laplacian(hg2, type = "random_walk")
  L2 <- unclass(laplacian_permuted)
  expect_equal(L2, L1[perm, perm], ignore_attr = TRUE, tolerance = 1e-12)
})

# ---- clustering --------------------------------------------------------

test_that(".hg_cluster_fit recovers the planted two communities", {
  hg <- .hl_planted()
  cl <- .hg_cluster_fit(hg, k = 2, seed = 1)
  expect_s3_class(cl, "net_hg_cluster")
  a <- hg_get(cl)
  expect_equal(names(a), c("node", "cluster", "pi", "dim1", "dim2"))
  expect_equal(nrow(a), 6L)
  expect_equal(sum(a$pi), 1, tolerance = 1e-10)
  expect_equal(dim(cl$embedding), c(6L, 2L))
  # {a,b,c} together, {d,e,f} together
  expect_length(unique(a$cluster[a$node %in% c("a", "b", "c")]), 1L)
  expect_length(unique(a$cluster[a$node %in% c("d", "e", "f")]), 1L)
  expect_false(a$cluster[a$node == "a"] == a$cluster[a$node == "d"])
  # first-appearance labelling: node "a" is in "Cluster 1"
  expect_identical(a$cluster[a$node == "a"], "Cluster 1")
})

test_that("clustering is stable across seeds on separated structure", {
  hg <- .hl_planted()
  parts <- lapply(c(1L, 42L, 99L), function(s) {
    hg_get(.hg_cluster_fit(hg, k = 2, seed = s))$cluster
  })
  expect_identical(parts[[1]], parts[[2]])
  expect_identical(parts[[1]], parts[[3]])
})

test_that("RDC-SymNMF follows Algorithm 2 and decreases Eq. 16", {
  hg <- .hl_planted()
  cl <- .hg_cluster_fit(hg, k = 2, type = "random_walk",
                           algorithm = "symnmf", nstart = 3, seed = 7,
                           max_iter = 1000, tol = 1e-8)
  expect_s3_class(cl, "net_hg_cluster")
  expect_identical(cl$algorithm, "symnmf")
  expect_true(all(cl$embedding >= 0))
  expect_equal(dim(cl$embedding), c(6L, 2L))
  expect_true(all(diff(cl$params$objective_history) <= 1e-8))
  rw_laplacian <- hg_laplacian(hg, "random_walk")
  expect_equal(cl$params$objective,
               sum((diag(hg$n_nodes) -
                      unclass(rw_laplacian) -
                      tcrossprod(cl$embedding))^2),
               tolerance = 1e-8)
  assignment <- max.col(cl$embedding, ties.method = "first")
  expect_identical(cl$clusters$cluster,
                   paste("Cluster", match(assignment, unique(assignment))))
  expect_length(unique(cl$clusters$cluster[1:3]), 1L)
  expect_length(unique(cl$clusters$cluster[4:6]), 1L)
  expect_false(cl$clusters$cluster[1] == cl$clusters$cluster[4])
})

test_that("RDC-SymNMF is deterministic for a fixed seed", {
  args <- list(hg = .hl_planted(), k = 2, algorithm = "symnmf",
               nstart = 2, seed = 11, max_iter = 100)
  a <- do.call(.hg_cluster_fit, args)
  b <- do.call(.hg_cluster_fit, args)
  expect_identical(a$clusters, b$clusters)
  expect_equal(a$embedding, b$embedding)
  expect_equal(a$params$objective_history, b$params$objective_history)
})


test_that("summary.net_hg_cluster returns tidy shares", {
  cl <- .hg_cluster_fit(.hl_planted(), k = 2, seed = 1)
  s <- summary(cl)
  expect_true(is.data.frame(s))
  expect_equal(names(s), c("cluster", "size", "share"))
  expect_equal(sum(s$share), 1, tolerance = 1e-12)
  expect_invisible(print(cl))
})

test_that("plot.net_hg_cluster panels are ggplots", {
  skip_on_cran()
  cl <- .hg_cluster_fit(.hl_planted(), k = 2, seed = 1)
  spectrum_plot <- plot(cl, what = "spectrum")
  expect_s3_class(spectrum_plot, "ggplot")
  embedding_plot <- plot(cl, what = "embedding")
  expect_s3_class(embedding_plot, "ggplot")
})

# ---- transduction ------------------------------------------------------

test_that("transduction closed form equals the Neumann series", {
  hg <- .hl_planted()
  zhou_laplacian <- hg_laplacian(hg, type = "zhou")
  L <- unclass(zhou_laplacian)
  n <- nrow(L)
  S <- diag(n) - L
  xi <- 0.9
  y <- as.numeric(seq_len(n) == 1L)
  f_closed <- unname((1 - xi) * solve(diag(n) - xi * S, y))
  f_series <- numeric(n)
  term <- y
  # geometric-series reference; sequential by construction
  for (t in 0:3000) {
    f_series <- f_series + (1 - xi) * xi^t * term
    term <- as.vector(S %*% term)
  }
  expect_equal(f_closed, f_series, tolerance = 1e-10)
})

test_that("balanced seeds classify the planted communities correctly", {
  hg <- .hl_planted()
  tr <- .hg_transduction_fit(
    hg, labels = c(a = "x", b = "x", e = "y", f = "y"), xi = 0.9
  )
  p <- hg_get(tr)
  expect_identical(p$predicted[p$node %in% c("a", "b", "c")],
                   rep("x", 3L))
  expect_identical(p$predicted[p$node %in% c("e", "f")], rep("y", 2L))
  expect_true(all(p$margin >= 0))
  expect_invisible(print(tr))
})

test_that("transduction score accessor is tidy long format", {
  hg <- .hl_planted()
  tr <- .hg_transduction_fit(hg, labels = c(a = "x", d = "y"))
  sc <- hg_get(tr, what = "scores")
  expect_equal(names(sc), c("node", "class", "score"))
  expect_equal(nrow(sc), hg$n_nodes * 2L)
  s <- summary(tr)
  expect_equal(names(s),
               c("class", "n_labeled", "n_predicted", "mean_margin"))
  p <- plot(tr)
  expect_s3_class(p, "ggplot")
})

test_that("transduction works with the random_walk Laplacian and weights", {
  hg <- .hl_weighted()
  tr <- .hg_transduction_fit(hg, labels = c(a = "x", e = "y"),
                                type = "random_walk")
  expect_s3_class(tr, "net_hg_transduction")
  predictions <- hg_get(tr)
  expect_equal(nrow(predictions), hg$n_nodes)
})

# ---- error paths -------------------------------------------------------

test_that("disconnected hypergraphs raise a classed condition", {
  events <- data.frame(person = c("a", "b", "c", "d"),
                       meeting = c("m1", "m1", "m2", "m2"),
                       stringsAsFactors = FALSE)
  hg <- hypergraph_membership(events, node = "person", hyperedge = "meeting")
  expect_error(hg_laplacian(hg),
               class = "hypergraphs_hypergraph_disconnected")
  expect_error(.hg_cluster_fit(hg, k = 2),
               class = "hypergraphs_hypergraph_disconnected")
})

test_that("argument contracts are enforced", {
  hg <- .hl_planted()
  expect_error(.hg_cluster_fit(hg, k = 1), "between 2 and")
  expect_error(.hg_cluster_fit(hg, k = 6), "between 2 and")
  expect_error(hg_laplacian(hg, edge_weights = c(1, 2)),
               "one per hyperedge")
  expect_error(hg_laplacian(hg, edge_weights = rep(-1, 5)),
               "positive")
  expect_error(.hg_transduction_fit(hg, labels = c(a = "x")),
               "two distinct classes")
  expect_error(.hg_transduction_fit(hg, labels = c(zz = "x", a = "y")),
               "Unknown node names")
  expect_error(.hg_transduction_fit(hg, labels = c(a = "x", d = "y"),
                                       xi = 1.5),
               "xi")
})

# ---- class-mass normalization ------------------------------------------

test_that("class_mass decision rule matches a hand-computed fixture", {
  # class A has 10x the spread mass; raw argmax picks A everywhere, the
  # normalized rule recovers row 2 for B: decision = F / colSums(F)
  f <- matrix(c(0.60, 0.50, 0.40,
                0.05, 0.09, 0.02), nrow = 3,
              dimnames = list(c("n1", "n2", "n3"), c("A", "B")))
  lab <- c("A", NA, NA)
  raw <- .hl_score_predictions(f, lab, "none")
  cmn <- .hl_score_predictions(f, lab, "class_mass")
  expect_identical(raw$predicted, c("A", "A", "A"))
  # hand: colSums = (1.5, 0.16); F/mass = A: .4 .3333 .2667 / B: .3125 .5625 .125
  expect_identical(cmn$predicted, c("A", "B", "A"))
  expect_equal(cmn$score, c(0.4, 0.5625, 4 / 15), tolerance = 1e-12)
  expect_equal(cmn$margin, c(0.4 - 0.3125, 0.5625 - 1 / 3, 4 / 15 - 0.125),
               tolerance = 1e-12)
})

test_that("class_mass predictions are invariant to per-class score scaling", {
  set.seed(7)
  f <- matrix(runif(20, 0.1, 1), nrow = 10,
              dimnames = list(paste0("n", seq_len(10)), c("A", "B")))
  scaled <- f
  scaled[, "A"] <- scaled[, "A"] * 7
  lab <- rep(NA_character_, 10)
  expect_identical(.hl_score_predictions(f, lab, "class_mass")$predicted,
                   .hl_score_predictions(scaled, lab, "class_mass")$predicted)
})

test_that("transduction engines accept normalization end to end", {
  hg <- .hl_planted()
  raw <- .hg_transduction_fit(hg, labels = c(a = "x", d = "y"))
  cmn <- .hg_transduction_fit(hg, labels = c(a = "x", d = "y"),
                                 normalization = "class_mass")
  # class_mass recovers the planted partition {a,b,c} / {d,e,f}; the raw
  # rule does not (y's larger spread mass pulls b and c across the bridge)
  expect_identical(cmn$predictions$predicted,
                   c("x", "x", "x", "y", "y", "y"))
  expect_identical(raw$predictions$predicted,
                   c("x", "y", "y", "y", "y", "y"))
  expect_identical(cmn$normalization, "class_mass")
  expect_identical(raw$normalization, "none")
  # scores stay the raw spread scores under either rule
  expect_identical(cmn$scores, raw$scores)
  expect_error(.hg_transduction_fit(hg, labels = c(a = "x", d = "y"),
                                       normalization = "bogus"))
})

test_that("zero-mass classes are refused with a classed condition", {
  f <- matrix(c(0.5, 0.4, 0, 0), nrow = 2,
              dimnames = list(c("n1", "n2"), c("A", "B")))
  expect_error(.hl_score_predictions(f, c("A", NA), "class_mass"),
               class = "hypergraphs_bad_input")
})

# ---- Audit regressions (2026-10-06) ---------------------------------------

# the same hypergraph with its empty hyperedges (and only those) removed
.hl_drop_empty <- function(hg) {
  keep <- colSums(hg$incidence != 0) > 0
  .thg_from_incidence(hg$incidence[, keep, drop = FALSE], params = hg$params)
}

test_that("A04: empty hyperedges contribute nothing to the Laplacians", {
  hg <- random_hypergraph("gnp", n = 3, m = 4, p = 0.5, seed = 4)
  expect_true(any(colSums(hg$incidence) == 0))
  ref <- .hl_drop_empty(hg)
  lapply(c("zhou", "random_walk"), \(ty) {
    got <- hg_laplacian(hg, type = ty)
    want <- hg_laplacian(ref, type = ty)
    expect_true(all(is.finite(got)))
    expect_equal(unclass(got)[, ], unclass(want)[, ], tolerance = 1e-12,
                 ignore_attr = TRUE)
    expect_equal(attr(got, "pi"), attr(want, "pi"), tolerance = 1e-12)
    # one reported weight per hyperedge, the empty one included
    expect_length(attr(got, "edge_weights"), hg$n_hyperedges)
  })
  # explicit weights stay aligned with the incidence columns
  w <- c(2, 5, 3, 4)
  keep <- colSums(hg$incidence) > 0
  got <- hg_laplacian(hg, type = "random_walk", edge_weights = w)
  want <- hg_laplacian(ref, type = "random_walk", edge_weights = w[keep])
  expect_equal(unclass(got)[, ], unclass(want)[, ], tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_identical(attr(got, "edge_weights"), w)
})

test_that("A04: walks, PageRank and downstream fits ignore empty hyperedges", {
  hg <- random_hypergraph("gnp", n = 3, m = 4, p = 0.5, seed = 4)
  ref <- .hl_drop_empty(hg)
  expect_equal(hg_pagerank(hg), hg_pagerank(ref), tolerance = 1e-12)
  expect_equal(hg_centrality(hg, type = "pagerank"),
               hg_centrality(ref, type = "pagerank"), tolerance = 1e-12)
  lab <- c(V1 = "x", V3 = "y")
  expect_equal(.hg_transduction_fit(hg, lab)$scores,
               .hg_transduction_fit(ref, lab)$scores, tolerance = 1e-12)
  # seed 1: connected, with at least one empty hyperedge
  big <- random_hypergraph("gnp", n = 8, m = 12, p = 0.3, seed = 1)
  expect_true(any(colSums(big$incidence) == 0) && .hl_connected(big))
  expect_identical(.hg_cluster_fit(big, k = 2, seed = 1)$clusters,
                   .hg_cluster_fit(.hl_drop_empty(big), k = 2,
                                   seed = 1)$clusters)
})

test_that("A05: hg_laplacian on a sparse hypergraph equals the dense one", {
  skip_on_cran()
  long <- data.frame(
    node = c("a", "b", "b", "c", "c", "d", "a", "d"),
    hyperedge = c("X", "X", "Y", "Y", "Z", "Z", "W", "W"),
    hours = c(2, 1, 3, 1, 2, 2, 1, 4)
  )
  dense <- hypergraph_membership(long, node = "node", hyperedge = "hyperedge",
                            weight = "hours")
  sparse <- hypergraph_membership(long, node = "node", hyperedge = "hyperedge",
                             weight = "hours", sparse = TRUE)
  lapply(list(NULL, c(1, 2, 3, 4)), \(w) lapply(c("zhou", "random_walk"),
    \(ty) {
      d <- hg_laplacian(dense, type = ty, edge_weights = w)
      s <- hg_laplacian(sparse, type = ty, edge_weights = w)
      expect_s4_class(s, "symmetricMatrix")
      expect_identical(dimnames(s), dimnames(d))
      expect_equal(as.matrix(s), unclass(d)[, ], tolerance = 1e-10,
                   ignore_attr = TRUE)
      expect_equal(attr(s, "pi"), attr(d, "pi"), tolerance = 1e-10)
      expect_equal(attr(s, "edge_weights"), attr(d, "edge_weights"),
                   tolerance = 1e-12)
      expect_identical(attr(s, "type"), ty)
    }))
  # disconnected sparse input keeps the classed condition
  split_long <- data.frame(node = c("a", "b", "c", "d"),
                           hyperedge = c("X", "X", "Y", "Y"))
  expect_error(
    hg_laplacian(hypergraph_membership(split_long, node = "node",
                                  hyperedge = "hyperedge", sparse = TRUE)),
    class = "hypergraphs_hypergraph_disconnected"
  )
})

test_that("cluster and NMF iteration controls refuse Inf and fractions", {
  hg <- .hl_planted()
  lapply(list(Inf, 2.5, 0, NA), \(bad) {
    expect_error(.hg_cluster_fit(hg, k = 2, nstart = bad),
                 class = "hypergraphs_bad_input")
    expect_error(.hg_cluster_fit(hg, k = 2, algorithm = "symnmf",
                                 max_iter = bad),
                 class = "hypergraphs_bad_input")
  })
  lapply(list(Inf, 0, -1), \(bad) {
    expect_error(.hg_cluster_fit(hg, k = 2, tol = bad),
                 class = "hypergraphs_bad_input")
  })
  lapply(list(Inf, 1, 6, 2.5), \(bad) {
    expect_error(.hg_cluster_fit(hg, k = bad), class = "hypergraphs_bad_input")
  })
})

test_that("dense-only engines refuse sparse input with a classed condition", {
  long <- data.frame(
    node = c("a", "b", "b", "c", "c", "d", "a", "d"),
    hyperedge = c("X", "X", "Y", "Y", "Z", "Z", "W", "W")
  )
  sparse <- hypergraph_membership(long, node = "node", hyperedge = "hyperedge",
                             sparse = TRUE)
  expect_error(.hg_cluster_fit(sparse, k = 2),
               class = "hypergraphs_sparse_unsupported")
  expect_error(.hg_transduction_fit(sparse, c(a = "x", c = "y")),
               class = "hypergraphs_sparse_unsupported")
})

test_that("A16: the embedding plot builds for more than nine clusters", {
  skip_on_cran()
  hg <- random_hypergraph("uniform", n = 12, m = 30, k = 3, seed = 1)
  lapply(c(2L, 9L, 10L), \(k) {
    fit <- .hg_cluster_fit(hg, k = k, seed = 1)
    built <- ggplot2::ggplot_build(plot(fit, what = "embedding"))$data[[1L]]
    realized <- length(unique(fit$clusters$cluster))
    pairs <- unique(built[c("group", "colour", "shape")])
    expect_identical(nrow(pairs), realized)
    # every cluster has a distinct colour-shape pair, colours Okabe-Ito only
    expect_identical(nrow(unique(pairs[c("colour", "shape")])), realized)
    expect_true(all(pairs$colour %in% c("#E69F00", "#56B4E9", "#009E73",
                                        "#F0E442", "#0072B2", "#D55E00",
                                        "#CC79A7", "#999999", "#000000")))
  })
  # fewer realized clusters than requested (as NMF can leave one empty)
  fit <- .hg_cluster_fit(hg, k = 10, seed = 1)
  fit$clusters$cluster[fit$clusters$cluster == "Cluster 10"] <- "Cluster 1"
  built <- ggplot2::ggplot_build(plot(fit, what = "embedding"))$data[[1L]]
  expect_identical(length(unique(built$group)), 9L)
})

test_that("hg_cluster() warns when the spectrum does not identify k clusters", {
  skip_on_cran()
  d <- data.frame(node = c("a", "b", "c", "c", "d", "e"),
                  hyperedge = c(1, 1, 1, 2, 2, 2))
  dense <- hypergraph_membership(d, node = "node", hyperedge = "hyperedge")
  sparse <- hypergraph_membership(d, node = "node", hyperedge = "hyperedge",
                             sparse = TRUE)
  # eigenvalues 0, 1/3, 1, 1, 1: the third and fourth coincide
  values <- hg_cluster(dense, k = 2, what = "eigenvalues")$value
  expect_equal(values[3:4], c(1, 1), tolerance = 1e-12)
  expect_warning(hg_cluster(dense, k = 3, seed = 1),
                 class = "hypergraphs_tied_spectrum")
  expect_warning(hg_cluster(sparse, k = 3, seed = 1),
                 class = "hypergraphs_tied_spectrum")
  # an identified k is silent, and so is SymNMF, which uses no eigenvectors
  expect_no_warning(hg_cluster(dense, k = 2, seed = 1))
  expect_no_warning(hg_cluster(sparse, k = 2, seed = 1))
  expect_no_warning(
    suppressWarnings(hg_cluster(dense, k = 3, seed = 1, algorithm = "symnmf"),
                     classes = "hypergraphs_no_converge"),
    class = "hypergraphs_tied_spectrum")
  # SymNMF that stops at max_iter says so
  expect_warning(hg_cluster(dense, k = 3, seed = 1, algorithm = "symnmf",
                            max_iter = 2L),
                 class = "hypergraphs_no_converge")
})

# ---- Audit regressions (2026-11-01) ---------------------------------------

.lap_two_blocks <- function(sparse = FALSE) {
  d <- data.frame(
    node = c("a", "b", "c", "a", "b", "b", "c", "d", "d", "e", "f",
             "e", "f", "g", "f", "g", "h", "e", "g", "h"),
    edge = c(rep("x1", 3), rep("x2", 2), rep("x3", 3), rep("y1", 3),
             rep("y2", 3), rep("y3", 3), rep("y4", 3)))
  hypergraph_membership(d, node = "node", hyperedge = "edge", sparse = sparse)
}

test_that("the Laplacian matches Zhou et al. (2007) written out by hand", {
  hg <- .lap_two_blocks()
  h <- (hg$incidence > 0) * 1
  w <- seq_len(ncol(h)) / 2
  d_v <- as.numeric(h %*% w)
  by_hand <- diag(nrow(h)) - diag(1 / sqrt(d_v)) %*% h %*% diag(w) %*%
    diag(1 / colSums(h)) %*% t(h) %*% diag(1 / sqrt(d_v))
  lap <- hg_laplacian(hg, edge_weights = w)
  expect_equal(unname(unclass(lap)[, ]), by_hand, tolerance = 1e-12,
               ignore_attr = TRUE)
  values <- eigen(by_hand, symmetric = TRUE)$values
  expect_true(all(values > -1e-12 & values < 2 + 1e-12))
})

test_that("spectral contracts raise hypergraphs_bad_input, not simpleError", {
  hg <- .lap_two_blocks()
  one <- hypergraph_membership(data.frame(node = "a", edge = "x"), node = "node",
                          hyperedge = "edge")
  empty <- .thg_from_incidence(
    matrix(0, 2, 0, dimnames = list(c("a", "b"), NULL)), params = list())
  expect_error(hg_laplacian(list()), class = "hypergraphs_bad_input")
  expect_error(hg_laplacian(one), class = "hypergraphs_bad_input")
  expect_error(hg_laplacian(empty), class = "hypergraphs_bad_input")
  expect_error(hg_laplacian(hg, edge_weights = -1),
               class = "hypergraphs_bad_input")
  expect_error(hg_laplacian(hg, edge_weights = c(1, 2)),
               class = "hypergraphs_bad_input")
  for (h in list(hg, .lap_two_blocks(sparse = TRUE))) {
    expect_error(hg_classify(h, c(a = "A", b = "A")),
                 class = "hypergraphs_bad_input")
    expect_error(hg_classify(h, c(a = "A", h = "B"), xi = 1),
                 class = "hypergraphs_bad_input")
    expect_error(hg_classify(h, c("A", "B")), class = "hypergraphs_bad_input")
  }
})

test_that("the spectrum panel of a sparse fit shows only computed eigenvalues", {
  fit <- .thg_sparse_cluster(.lap_two_blocks(sparse = TRUE), k = 2,
                             type = "zhou", edge_weights = NULL, nstart = 5L,
                             seed = 1)
  panel <- plot(fit, what = "spectrum")
  expect_identical(nrow(panel$data), length(fit$eigenvalues))
  expect_false(anyNA(panel$data$value))
})
