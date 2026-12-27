testthat::skip_on_cran()

test_that("hg_get() filters, orders and truncates the runs of a community fit", {
  skip_if_not_installed("igraph")
  dat <- data.frame(
    member = c("a", "b", "c", "a", "b", "d", "x", "y", "z", "x", "y", "c"),
    edge = rep(paste0("e", 1:4), each = 3)
  )
  h <- hypergraph_membership(dat, "member", "edge")
  expect_warning(
    fit <- hg_communities(h, type = "irmm", n_runs = 4, seeds = 1:4, max_iter = 1),
    class = "hypergraphs_no_converge")
  runs <- hg_get(fit, what = "runs")
  expect_identical(nrow(hg_get(fit, what = "runs", converged = TRUE)), 0L)
  expect_identical(hg_get(fit, what = "runs", converged = FALSE),
                   subset(runs, !converged, drop = FALSE) |> `rownames<-`(NULL))
  best <- hg_get(fit, what = "runs", sort_by = "modularity", top = 1)
  expect_identical(nrow(best), 1L)
  expect_equal(best$modularity, max(runs$modularity))
  # INVARIANT: sorting permutes the runs, it never drops or adds one
  sorted <- hg_get(fit, what = "runs", sort_by = "modularity")
  expect_setequal(sorted$run, runs$run)
  expect_false(is.unsorted(rev(sorted$modularity)))
  expect_identical(nrow(hg_get(fit, what = "sizes", top = 1)), 1L)
  expect_error(hg_get(fit, what = "sizes", converged = TRUE),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(fit, what = "runs", sort_by = "seed"),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(fit, what = "runs", converged = NA),
               class = "hypergraphs_bad_input")
  infomap <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
  expect_error(hg_get(infomap, what = "runs", converged = TRUE),
               class = "hypergraphs_bad_input")
})

# ---- Audit regressions (2026-10-06) ---------------------------------------

.cm_hg <- function(node, edge) {
  hypergraph_membership(data.frame(node = node, hyperedge = edge),
                   node = "node", hyperedge = "hyperedge")
}

test_that("A13: fits sharing fewer than two nodes have undefined agreement", {
  skip_if_not_installed("igraph")
  path <- .cm_hg(c("a", "b", "b", "c"), c("X", "X", "Y", "Y"))
  xy <- .cm_hg(c("x", "y"), c("Z", "Z"))
  ay <- .cm_hg(c("a", "y"), c("Z", "Z"))
  f <- hg_communities(path, n_runs = 2, trials = 2)
  g <- hg_communities(xy, n_runs = 2, trials = 2)
  one <- hg_communities(ay, n_runs = 2, trials = 2)
  expect_warning(cmp <- hg_compare_communities(a = f, b = g),
                 class = "hypergraphs_undefined_statistic")
  sim <- hg_get(cmp, what = "similarity")
  expect_identical(sim$n_nodes, 0L)
  expect_true(all(is.na(unlist(sim[c("ami", "ari", "nmi")]))))
  # a single shared node: still no pair of nodes to agree on
  expect_warning(cmp1 <- hg_compare_communities(a = f, b = one),
                 class = "hypergraphs_undefined_statistic")
  expect_identical(hg_get(cmp1, what = "similarity")$n_nodes, 1L)
  expect_true(is.na(hg_get(cmp1, what = "similarity")$ami))
  # same universe: defined, and identical fits agree perfectly
  expect_no_warning(same <- hg_compare_communities(a = f, b = f))
  expect_equal(unlist(hg_get(same, what = "similarity")[c("ami", "ari", "nmi")]),
               c(ami = 1, ari = 1, nmi = 1))
})

test_that("A14: comparison quality scores each fit's saved projection", {
  skip_if_not_installed("igraph")
  h <- .cm_hg(c("a", "b", "c", "d", "e", "f", "c", "d"),
              c("E1", "E1", "E1", "E2", "E2", "E2", "E3", "E3"))
  irmm <- hg_communities(h, type = "irmm", n_runs = 1)
  info <- hg_communities(h, n_runs = 2, trials = 2)
  q <- hg_get(hg_compare_communities(irmm = irmm, info = info, hg = h),
              what = "quality")
  # Newman's weighted modularity of the medoid on the IRMM reweighted graph,
  # Q = sum over same-community pairs of (A_ij - k_i k_j / 2m) / 2m
  w <- irmm$projection
  k <- rowSums(w)
  same <- outer(irmm$medoid$community, irmm$medoid$community, "==")
  modularity <- sum((w - outer(k, k) / sum(w))[same]) / sum(w)
  expect_equal(q$modularity[[1L]], modularity, tolerance = 1e-12)
  # Infomap fit: its saved projection is the association graph, so the score
  # equals the public quality verb on the same hypergraph
  expect_equal(q[2L, -1L],
               hg_community_quality(h, info), tolerance = 1e-12,
               ignore_attr = TRUE)
  # a directed citation fit has no undirected quality score
  hs <- h
  hs$edge_data <- data.frame(edge = c("E1", "E2", "E3"),
                             source = c("a", "d", "c"))
  directed <- hg_communities(hs, n_runs = 2, trials = 2,
                             method = "citation", directed = TRUE)
  expect_warning(
    mixed <- hg_compare_communities(info = info, dir = directed, hg = hs),
    class = "hypergraphs_undefined_statistic"
  )
  mixed_quality <- hg_get(mixed, what = "quality")
  expect_identical(mixed_quality$model, c("info", "dir"))
  expect_true(all(is.na(unlist(subset(mixed_quality, model == "dir",
                                      select = -model)))))
  expect_false(anyNA(subset(mixed_quality, model == "info",
                            select = c(coverage, modularity))))
})

test_that("A15: conflicting repeated partition entries are refused", {
  path <- .cm_hg(c("a", "b", "b", "c"), c("X", "X", "Y", "Y"))
  conflicting <- list(
    c(a = "A", a = "B", b = "A", c = "B"),
    data.frame(node = c("a", "a", "b", "c"), community = c("A", "B", "A", "B")),
    c(a = "A", b = NA, c = "B"),
    stats::setNames(c("A", "B", "A"), c("a", "", "c"))
  )
  lapply(conflicting, \(p) {
    expect_error(hg_modularity(path, partition = p),
                 class = "hypergraphs_bad_input")
    expect_error(hg_community_quality(path, p),
                 class = "hypergraphs_bad_input")
  })
  # an identical repeat is one assignment; a shuffled mapping is the same
  base <- hg_modularity(path, partition = c(a = "A", b = "A", c = "B"))
  expect_identical(
    hg_modularity(path, partition = c(a = "A", a = "A", b = "A", c = "B")),
    base)
  expect_identical(
    hg_modularity(path, partition = c(c = "B", a = "A", b = "A")), base)
  expect_identical(
    hg_community_quality(path, c(c = "B", a = "A", a = "A", b = "A")),
    hg_community_quality(path, c(a = "A", b = "A", c = "B")))
})

test_that("A17: the agreement heatmap keeps negative, zero and missing apart", {
  skip_if_not_installed("igraph")
  h <- .cm_hg(c("a", "b", "c", "d", "e", "f", "c", "d"),
              c("E1", "E1", "E1", "E2", "E2", "E2", "E3", "E3"))
  f <- hg_communities(h, n_runs = 2, trials = 2)
  g <- hg_communities(h, n_runs = 2, trials = 2, duplicate_edges = "collapse")
  k <- hg_communities(h, n_runs = 2, trials = 2, seeds = 3:4)
  cmp <- hg_compare_communities(a = f, b = g, c = k)
  cmp$similarity$ami <- c(-0.5, 0, NA)
  cmp$similarity$ari <- c(0.5, -1, 1)
  tiles <- ggplot2::ggplot_build(plot(cmp, what = "similarity"))$data[[1L]]
  m <- .thg_similarity_matrix(cmp)
  # map each tile back to its matrix cell (y counts rows from the bottom)
  value <- m[cbind(nrow(m) + 1L - tiles$y, tiles$x)]
  fill_of <- function(v) unique(tiles$fill[!is.na(value) & value == v])
  expect_identical(fill_of(0), "#FFFFFF")
  expect_length(unique(c(fill_of(-0.5), fill_of(-1), fill_of(0),
                         fill_of(0.5), fill_of(1))), 5L)
  expect_identical(fill_of(-1), "#D33F6A")
  expect_identical(fill_of(1), "#4A6FE3")
  missing_fill <- unique(tiles$fill[is.na(value)])
  expect_identical(missing_fill, "#999999")
  expect_false(missing_fill %in% c(fill_of(-0.5), fill_of(0), fill_of(0.5)))
})

test_that("parallel community runs reproduce the serial fit exactly", {
  skip_if_not_installed("igraph")
  skip_on_os("windows")
  h <- hypergraph_membership(utils::head(icsid_tribunals, 300),
                        node = "arbitrator", hyperedge = "case")
  serial <- hg_communities(h, n_runs = 6, trials = 5)
  forked <- hg_communities(h, n_runs = 6, trials = 5, parallel = TRUE,
                           n_cores = 2)
  expect_identical(forked, serial)
  serial <- suppressWarnings(hg_communities(h, type = "irmm", n_runs = 6))
  forked <- suppressWarnings(hg_communities(h, type = "irmm", n_runs = 6,
                                            parallel = TRUE, n_cores = 2))
  expect_identical(forked, serial)
})

test_that("parallel and n_cores are validated for both community types", {
  skip_if_not_installed("igraph")
  h <- hypergraph_membership(utils::head(icsid_tribunals, 60),
                        node = "arbitrator", hyperedge = "case")
  expect_error(hg_communities(h, n_runs = 2, parallel = NA),
               class = "hypergraphs_bad_input")
  expect_error(hg_communities(h, n_runs = 2, parallel = TRUE, n_cores = 0),
               class = "hypergraphs_bad_input")
  expect_error(hg_communities(h, type = "irmm", n_runs = 2, parallel = "yes"),
               class = "hypergraphs_bad_input")
})

test_that("IRMM's sparse passes give the dense clique reduction exactly", {
  h <- hypergraph_membership(utils::head(icsid_tribunals, 300),
                        node = "arbitrator", hyperedge = "case")
  dense <- .hg_mod_parts(h)
  sparse <- dense
  sparse$pattern <- methods::as(methods::as(dense$pattern, "CsparseMatrix"),
                                "generalMatrix")
  w <- seq(0.5, 2, length.out = length(dense$weights))
  expect_identical(unname(as.matrix(.hg_irmm_two_section(sparse, w))),
                   unname(.hg_irmm_two_section(dense, w)))
})

test_that("the size plot marks fits whose communities all share one size", {
  skip_if_not_installed("igraph")
  dat <- data.frame(
    member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z",
               "c", "x"),
    edge = c(rep(paste0("e", 1:4), each = 3), "e5", "e5")
  )
  h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
  multi <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
  binary <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2,
                           duplicate_edges = "collapse")
  comparison <- hg_compare_communities(mh = multi, bh = binary)
  expect_true("n_runs" %in% names(hg_get(comparison)))
  # each medoid here has one distinct community size, which a step line
  # alone cannot draw
  built <- ggplot2::ggplot_build(plot(comparison))
  points <- built$data[[2L]]
  expect_identical(nrow(points),
                   nrow(unique(hg_get(comparison, what = "sizes")[c("model", "n_nodes")])))
})

# ---- Literature fix (2026-11-22): the map equation's codelength -------------

test_that("Infomap codelength is the two-level map equation of the partition, not igraph's", {
  skip_if_not_installed("igraph")
  # Two triangles, each hyperedge twice, joined by the pair {c, d}. Association
  # weights: 1 inside a triangle, 1 on the bridge; total strength 14.
  h <- .cm_hg(c(rep(c("a", "b", "c"), 2), rep(c("d", "e", "f"), 2), "c", "d"),
              c(rep(c("T1", "T2"), each = 3), rep(c("T3", "T4"), each = 3),
                "B", "B"))
  fit <- hg_communities(h, n_runs = 2, trials = 5, seeds = 1:2)
  medoid <- hg_get(fit)
  expect_identical(length(unique(medoid$community)), 2L)
  expect_identical(length(unique(subset(medoid, node %in% c("a", "b", "c"))$community)), 1L)
  # Rosvall & Bergstrom (2008), by hand: p = (2, 2, 3, 3, 2, 2) / 14, exit
  # flow 1/14 per module, module flow 1/2:
  # L = plogp(2/14) - 2 * 2 plogp(1/14) - sum plogp(p) + 2 plogp(1/14 + 1/2)
  expect_equal(hg_get(fit, what = "runs")$codelength,
               rep(2.3207303568337903, 2), tolerance = 1e-12)
  # igraph's own codelength (recorded teleportation 0.15) is a different number
  graph <- igraph::graph_from_adjacency_matrix(fit$projection, mode = "undirected",
                                               weighted = TRUE)
  expect_gt(abs(igraph::cluster_infomap(graph)$codelength - 2.3207303568337903), 1e-3)
  # INVARIANT: relabelling the nodes leaves the codelength unchanged
  relabelled <- .cm_hg(c(rep(c("z", "y", "x"), 2), rep(c("w", "v", "u"), 2), "x", "w"),
                       c(rep(c("T1", "T2"), each = 3), rep(c("T3", "T4"), each = 3),
                         "B", "B"))
  expect_equal(hg_get(hg_communities(relabelled, n_runs = 1, trials = 5),
                      what = "runs")$codelength,
               2.3207303568337903, tolerance = 1e-12)
})

test_that("plot() of hypergraph communities draws the regions and restores par", {
  skip_on_cran()
  skip_if_not_installed("igraph")
  meetings <- data.frame(
    member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z", "c", "x"),
    meeting = c(rep(paste0("m", 1:4), each = 3), "m5", "m5"))
  comm <- hg_communities(hypergraph(meetings, node = "member",
                                    hyperedge = "meeting"), n_runs = 2)
  file <- tempfile(fileext = ".png")
  grDevices::png(file)
  on.exit({grDevices::dev.off(); unlink(file)}, add = TRUE)
  old_mfrow <- graphics::par("mfrow")
  expect_identical(plot(comm), comm)
  expect_identical(graphics::par("mfrow"), old_mfrow)
})
