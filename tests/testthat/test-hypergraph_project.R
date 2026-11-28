# Fixture with hand-computable projections.
#
#   e1 = {a, b, c}   e2 = {c, d}   e3 = {a, d}   e4 = {a, b, c, d}
#
# association weights, w({u,v}) = sum_e 1/(|e| - 1):
#   ab = 1/2 + 1/3 = 5/6      ac = 1/2 + 1/3 = 5/6      ad = 1 + 1/3 = 4/3
#   bc = 1/2 + 1/3 = 5/6      bd =       1/3            cd = 1 + 1/3 = 4/3
# clique weights (all incidence weights are 1, so weighted == binary):
#   ab = 2  ac = 2  ad = 2  bc = 2  bd = 1  cd = 2
# pairwise hyperedge overlaps:
#   e1e2 = 1  e1e3 = 1  e1e4 = 3  e2e3 = 1  e2e4 = 2  e3e4 = 2
fixture <- function(weight = 1) {
  long <- data.frame(
    vertex = c("a", "b", "c", "c", "d", "a", "d", "a", "b", "c", "d"),
    edge = c("e1", "e1", "e1", "e2", "e2", "e3", "e3",
             "e4", "e4", "e4", "e4"),
    w = weight
  )
  hypergraph_membership(long, node = "vertex", hyperedge = "edge",
                              weight = "w")
}

test_that("association weights match the hand-computed values", {
  got <- hg_get(pairwise_network(fixture(), type = "association"))
  expect_identical(names(got), c("from", "to", "weight"))
  expect_identical(got$from, c("a", "a", "a", "b", "b", "c"))
  expect_identical(got$to, c("b", "c", "d", "c", "d", "d"))
  expect_equal(got$weight, c(5 / 6, 5 / 6, 4 / 3, 5 / 6, 1 / 3, 4 / 3))
})

test_that("clique weights match the hand-computed values", {
  got <- hg_get(pairwise_network(fixture(), type = "clique"))
  expect_identical(got$from, c("a", "a", "a", "b", "b", "c"))
  expect_identical(got$to, c("b", "c", "d", "c", "d", "d"))
  expect_equal(got$weight, c(2, 2, 2, 2, 1, 2))
})

test_that("INVARIANT: association degree equals hyperdegree", {
  # Each hyperedge adds exactly weight 1 around each of its members, so the
  # weighted degree in the projection is the number of incident hyperedges.
  # This is the random-walk property the 1/(|e| - 1) normalisation exists for.
  hg <- fixture()
  w <- pairwise_network(hg, type = "association")$weights
  expect_equal(as.numeric(rowSums(w)),
               as.numeric(rowSums(hg$incidence != 0)))
  expect_equal(as.numeric(rowSums(w)), c(3, 2, 3, 3))
})

test_that("INVARIANT: association degree counts non-singleton hyperedges", {
  # "pepper" occurs in one document only, so it is a singleton hyperedge with
  # no pairs to carry weight: the degree identity counts hyperedges of size
  # >= 2, not every incident hyperedge.
  hg <- text_hypergraph(c(
    a = "salt and soup and night", b = "soup and stars",
    c = "stars and night", d = "night and pepper and salt"
  ))
  membership <- hg$incidence != 0
  expect_true(any(colSums(membership) == 1))
  shared <- membership[, colSums(membership) >= 2, drop = FALSE]
  w <- pairwise_network(hg, type = "association")$weights
  expect_equal(as.numeric(rowSums(w)), as.numeric(rowSums(shared)))
})

test_that("INVARIANT: projections are invariant to input row order", {
  hg <- fixture()
  long <- data.frame(
    vertex = c("d", "a", "c", "b", "a", "c", "d", "b", "a", "c", "d"),
    edge = c("e4", "e3", "e1", "e4", "e1", "e2", "e2", "e1",
             "e4", "e4", "e3"),
    w = 1
  )
  shuffled <- hypergraph_membership(long, node = "vertex",
                                          hyperedge = "edge", weight = "w")
  association <- hg_get(pairwise_network(hg, type = "association"))
  association_shuffled <- hg_get(pairwise_network(shuffled, type = "association"))
  expect_equal(association, association_shuffled)
  line <- hg_line_graph(hg)
  line_shuffled <- hg_line_graph(shuffled)
  expect_equal(line, line_shuffled)
})

test_that("the clique projection is tcrossprod(incidence) with a zero diagonal", {
  hg <- fixture(weight = c(2, 1, 3, 1, 4, 2, 1, 1, 5, 1, 2))
  ours <- pairwise_network(hg, type = "clique")$weights
  oracle <- tcrossprod(as.matrix(hg$incidence))
  diag(oracle) <- 0
  expect_equal(unname(ours), unname(oracle))
})

test_that("weighted = FALSE drops the incidence weights", {
  weighted_hg <- fixture(weight = c(2, 1, 3, 1, 4, 2, 1, 1, 5, 1, 2))
  binary <- hg_get(pairwise_network(weighted_hg, type = "clique", weighted = FALSE))
  unweighted <- hg_get(pairwise_network(fixture(), type = "clique"))
  expect_equal(binary, unweighted)
})

test_that("s-line graph overlaps match, and s filters them", {
  hg <- fixture()
  s1 <- hg_line_graph(hg)
  expect_identical(s1$from, c("e1", "e1", "e1", "e2", "e2", "e3"))
  expect_identical(s1$to, c("e2", "e3", "e4", "e3", "e4", "e4"))
  expect_equal(s1$weight, c(1, 1, 3, 1, 2, 2))

  s2 <- hg_line_graph(hg, s = 2)
  expect_identical(s2$from, c("e1", "e2", "e3"))
  expect_identical(s2$to, c("e4", "e4", "e4"))
  expect_equal(s2$weight, c(3, 2, 2))

  s3 <- hg_line_graph(hg, s = 3)
  expect_equal(s3$weight, 3)
  s4 <- hg_line_graph(hg, s = 4)
  expect_identical(nrow(s4), 0L)
  expect_identical(names(s4),
                   c("from", "to", "weight"))
})

test_that("INVARIANT: the s = 1 line graph is the dual's clique projection", {
  hg <- fixture()
  line <- hg_line_graph(hg, s = 1)
  dual <- dual_hypergraph(hg)
  dual_projection <- hg_get(pairwise_network(dual, weighted = FALSE))
  expect_equal(line, dual_projection)
})

test_that("INVARIANT: sparse and dense incidences agree", {
  docs <- c(a = "salt and soup and night", b = "soup and stars",
            c = "stars and night", d = "night and pepper and salt")
  dense <- text_hypergraph(docs)
  sparse <- text_hypergraph(docs, sparse = TRUE)
  expect_true(methods::is(sparse$incidence, "sparseMatrix"))
  association_dense <- hg_get(pairwise_network(dense, type = "association"))
  association_sparse <- hg_get(pairwise_network(sparse, type = "association"))
  expect_equal(association_dense, association_sparse)
  clique_dense <- hg_get(pairwise_network(dense, type = "clique"))
  clique_sparse <- hg_get(pairwise_network(sparse, type = "clique"))
  expect_equal(clique_dense, clique_sparse)
  line_dense <- hg_line_graph(dense, s = 2)
  line_sparse <- hg_line_graph(sparse, s = 2)
  expect_equal(line_dense, line_sparse)
})

test_that("singleton hyperedges contribute nothing instead of dividing by zero", {
  long <- data.frame(vertex = c("a", "b", "c", "z"),
                     edge = c("e1", "e1", "e1", "solo"), w = 1)
  hg <- hypergraph_membership(long, node = "vertex", hyperedge = "edge",
                                    weight = "w")
  got <- hg_get(pairwise_network(hg, type = "association"))
  expect_true(all(is.finite(got$weight)))
  expect_false("z" %in% c(got$from, got$to))
  expect_equal(got$weight, c(0.5, 0.5, 0.5))
})

test_that("the matrix hand-off is symmetric, zero-diagonal and named", {
  hg <- fixture()
  w <- pairwise_network(hg, type = "association")$weights
  expect_equal(unname(as.matrix(w)), unname(t(as.matrix(w))))
  expect_equal(as.numeric(diag(as.matrix(w))), rep(0, 4))
  expect_identical(rownames(w), c("a", "b", "c", "d"))
  line <- hg_line_graph(hg, what = "matrix")
  expect_identical(rownames(line), c("e1", "e2", "e3", "e4"))
  expect_equal(as.numeric(diag(as.matrix(line))), rep(0, 4))
})

test_that("bad input raises classed conditions", {
  expect_error(hg_get(pairwise_network(42)), class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(list()), class = "hypergraphs_bad_input")
  expect_error(
    hg_get(pairwise_network(fixture(), type = "association", weighted = FALSE)),
    class = "hypergraphs_bad_input"
  )
  expect_error(
    hg_get(pairwise_network(fixture(), type = "association", weighted = TRUE)),
    class = "hypergraphs_bad_input"
  )
  expect_error(hg_get(pairwise_network(fixture(), weighted = NA)),
               class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(fixture(), s = 0), class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(fixture(), s = 1.5),
               class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(fixture(), s = c(1, 2)),
               class = "hypergraphs_bad_input")
})

test_that("pairwise_network() returns a network object whose hg_get() edges are the projection", {
  hg <- fixture()
  net <- pairwise_network(hg)
  expect_s3_class(net, "net_hg_pairwise")
  expect_s3_class(net, "netobject")
  expect_s3_class(net, "cograph_network")
  edges <- hg_get(net)
  expect_named(edges, c("from", "to", "weight"))
  # every edge weight is the number of hyperedges holding both nodes
  b <- (as.matrix(hg$incidence) != 0) * 1
  co <- tcrossprod(b)
  expect_equal(edges$weight, unname(co[cbind(edges$from, edges$to)]))
  nodes <- hg_get(net, what = "nodes", sort_by = "strength")
  expect_named(nodes, c("node", "degree", "strength"))
  expect_true(!is.unsorted(rev(nodes$strength)))
  expect_equal(sum(nodes$strength), 2 * sum(edges$weight))
  top_edge <- hg_get(net, sort_by = "weight", top = 1)
  expect_equal(top_edge$weight, max(edges$weight))
})

test_that("hypergraph() reads a pairwise_network() result as a network", {
  hg <- fixture()
  net <- pairwise_network(hg)
  back <- hypergraph(net, p = 0)
  members <- vapply(strsplit(hg_get(back)$members, ", ", fixed = TRUE),
                    \(e) paste(sort(e), collapse = "+"), "")
  expect_setequal(members, paste(hg_get(net)$from, hg_get(net)$to, sep = "+"))
})

test_that("plot() of a pairwise_network() result plots through cograph and returns it", {
  net <- pairwise_network(fixture())
  path <- tempfile(fileext = ".png")
  grDevices::png(path)
  on.exit({ grDevices::dev.off(); unlink(path) }, add = TRUE)
  expect_identical(withVisible(plot(net))$visible, FALSE)
  expect_identical(plot(net, layout = "circle", node_fill = "#E69F00"), net)
})

test_that("A15: a hyperedge given two different sources is refused", {
  path <- hypergraph_membership(
    data.frame(node = c("a", "b", "b", "c"), hyperedge = c("X", "X", "Y", "Y")),
    node = "node", hyperedge = "hyperedge"
  )
  expect_error(
    pairwise_network(path, type = "citation",
                     edge_source = c(X = "s1", X = "s2", Y = "s3")),
    class = "hypergraphs_bad_input")
  expect_error(
    pairwise_network(path, type = "citation",
                     edge_source = data.frame(edge = c("X", "X", "Y"),
                                              source = c("s1", "s2", "s3"))),
    class = "hypergraphs_bad_input")
  # an identical repeat and a shuffled mapping give the same projection
  base <- hg_get(pairwise_network(path, type = "citation",
                                  edge_source = c(X = "s1", Y = "s3")))
  expect_identical(
    hg_get(pairwise_network(path, type = "citation",
                            edge_source = c(Y = "s3", X = "s1", X = "s1"))),
    base)
})

# ---- Audit regressions (2026-11-01) ---------------------------------------

test_that("a symmetric matrix stored as its lower triangle keeps its pairs", {
  w <- matrix(c(0, 2, 1, 2, 0, 0, 1, 0, 0), 3, 3,
              dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  lower <- Matrix::forceSymmetric(Matrix::Matrix(w, sparse = TRUE),
                                  uplo = "L")
  upper <- Matrix::forceSymmetric(Matrix::Matrix(w, sparse = TRUE),
                                  uplo = "U")
  expected <- data.frame(from = c("a", "a"), to = c("b", "c"),
                         weight = c(2, 1))
  expect_identical(.thg_tidy_pairs(lower, rownames(w)), expected)
  expect_identical(.thg_tidy_pairs(upper, rownames(w)), expected)
  expect_identical(.thg_tidy_pairs(w, rownames(w)), expected)
})

test_that("the line graph of a hypergraph without hyperedges is empty", {
  empty <- matrix(0, 3, 0, dimnames = list(c("a", "b", "c"), NULL))
  for (inc in list(empty, Matrix::Matrix(empty, sparse = TRUE))) {
    hg <- .thg_from_incidence(inc, params = list())
    out <- hg_line_graph(hg)
    expect_named(out, c("from", "to", "weight"))
    expect_identical(nrow(out), 0L)
    expect_identical(dim(hg_line_graph(hg, what = "matrix")), c(0L, 0L))
  }
})

test_that("projection flags and the line-graph threshold are classed", {
  hg <- hypergraph_membership(
    data.frame(node = c("a", "b", "c", "b", "c", "d"),
               edge = c("e1", "e1", "e1", "e2", "e2", "e2")),
    node = "node", hyperedge = "edge")
  expect_error(pairwise_network(hg, weighted = NA),
               class = "hypergraphs_bad_input")
  expect_error(pairwise_network(hg, type = "association",
                                self_association = NA),
               class = "hypergraphs_bad_input")
  expect_error(pairwise_network(hg, type = "citation",
                                edge_source = c(e1 = "a", e2 = "d"),
                                directed = NA),
               class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(hg, s = 0), class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(hg, s = 1.5), class = "hypergraphs_bad_input")
  expect_error(hg_line_graph(hg, s = c(1, 2)), class = "hypergraphs_bad_input")
})

test_that("a missing or misnamed source is a classed error naming real routes", {
  # the message used to point at a `source =` argument of
  # hypergraph_temporal(), which does not exist
  d <- data.frame(cited = c("a", "b", "b", "c"), block = c("x", "x", "y", "y"),
                  citing = c("s1", "s1", "s2", "s2"))
  hg <- hypergraph_membership(d, node = "cited", hyperedge = "block")
  expect_error(pairwise_network(hg, type = "citation"),
               class = "hypergraphs_bad_input")
  err <- tryCatch(pairwise_network(hg, type = "citation"),
                  hypergraphs_bad_input = identity)
  expect_false(grepl("temporal", conditionMessage(err)))
  expect_error(pairwise_network(hg, type = "citation", edge_source = "citer"),
               class = "hypergraphs_bad_input")
  expect_error(pairwise_network(hg, type = "association",
                                self_association = TRUE),
               class = "hypergraphs_bad_input")
  # the attribute column named in the message is the working route
  expect_identical(
    hg_get(pairwise_network(hg, type = "citation", edge_source = "citing")),
    data.frame(from = c("a", "b", "b", "c"), to = c("s1", "s1", "s2", "s2"),
               weight = c(1, 1, 1, 1)))
})

test_that("the pairwise network prints its size, weights and strongest edges, and points at hg_get()", {
  meetings <- data.frame(person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
                         meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
  net <- pairwise_network(hypergraph(meetings, node = "person", hyperedge = "meeting"))
  out <- capture.output(print(net, n = 2))
  expect_identical(out[1L], "Pairwise network of a hypergraph: 5 nodes, 4 edges (undirected)")
  expect_identical(out[2L], "Weights: 1 to 2")
  expect_match(out[5L], "Alice.*Bob.*2")
  expect_false(any(grepl("extract_|as.data.frame", out)))
  expect_match(utils::tail(out, 1L), "hg_get()", fixed = TRUE)
  expect_invisible(print(net))
})

test_that("pairwise_network() keeps the distinct sets, most frequent first", {
  skip_on_cran()
  membership <- data.frame(
    node = c("a", "b", "c", "a", "b", "c", "c", "d", "e"),
    hyperedge = c(1, 1, 1, 2, 2, 2, 3, 3, 4))
  net <- pairwise_network(hypergraph(membership, node = "node",
                                     hyperedge = "hyperedge"))
  # {e} has no pair and is left out; {a, b, c} is held twice
  expect_identical(net$hyperedge_sets, list(c("a", "b", "c"), c("c", "d")))
  expect_identical(net$hyperedge_counts, c(2, 1))
})

test_that("plot() of a pairwise network draws with and without the sets", {
  skip_on_cran()
  membership <- data.frame(
    node = c("a", "b", "c", "a", "b", "c", "c", "d"),
    hyperedge = c(1, 1, 1, 2, 2, 2, 3, 3))
  net <- pairwise_network(hypergraph(membership, node = "node",
                                     hyperedge = "hyperedge"))
  file <- tempfile(fileext = ".png")
  grDevices::png(file)
  on.exit({grDevices::dev.off(); unlink(file)}, add = TRUE)
  old_mfrow <- graphics::par("mfrow")
  expect_identical(plot(net), net)
  expect_identical(plot(net, overlay = FALSE), net)
  # the strip for the key is undone on exit
  expect_identical(graphics::par("mfrow"), old_mfrow)
  expect_error(plot(net, overlay = "yes"), class = "hypergraphs_bad_input")
  expect_error(plot(net, top = 0), class = "hypergraphs_bad_input")
})

test_that("the pairwise theme is registered with cograph", {
  skip_on_cran()
  theme <- cograph::get_theme("hypergraphs")
  expect_false(is.null(theme))
  expect_identical(theme$get("node_border_color"), theme$get("node_border"))
})

test_that("the ring order puts strongly tied nodes next to each other", {
  skip_on_cran()
  # two tight pairs, a-b and c-d, weakly tied across
  # rows in the order a, c, b, d so that the input order separates the pairs
  w <- matrix(c(0, 1, 9, 1,
                1, 0, 1, 9,
                9, 1, 0, 1,
                1, 9, 1, 0), 4, 4,
              dimnames = list(c("a", "c", "b", "d"), c("a", "c", "b", "d")))
  # on a ring of four, two positions are neighbours unless they are opposite
  neighbours <- \(ring, u, v) abs(match(u, ring) - match(v, ring)) != 2L
  ring <- rownames(w)[.hg_ring_order(w)]
  expect_true(neighbours(ring, "a", "b"))
  expect_true(neighbours(ring, "c", "d"))
  shuffled <- w[c(4, 2, 3, 1), c(4, 2, 3, 1)]
  ring_shuffled <- rownames(shuffled)[.hg_ring_order(shuffled)]
  expect_true(neighbours(ring_shuffled, "a", "b"))
  expect_true(neighbours(ring_shuffled, "c", "d"))
})
