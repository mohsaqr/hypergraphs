# ---- hypergraph_cliques() tests --------------------------------------------

# Helpers ------------------------------------------------------------------

.hg_triangle_adj <- function() {
  # 3-node triangle (one 3-clique, three 2-edges)
  adj <- matrix(c(0, 1, 1,
                  1, 0, 1,
                  1, 1, 0), 3L, 3L)
  rownames(adj) <- colnames(adj) <- c("A", "B", "C")
  adj
}

.hg_two_triangles_adj <- function() {
  # Two disjoint triangles (A-B-C and D-E-F): 2 cliques, 6 pairwise edges
  adj <- matrix(0L, 6L, 6L)
  rownames(adj) <- colnames(adj) <- c("A", "B", "C", "D", "E", "F")
  for (e in list(c(1, 2), c(1, 3), c(2, 3),
                 c(4, 5), c(4, 6), c(5, 6))) {
    adj[e[1], e[2]] <- adj[e[2], e[1]] <- 1L
  }
  adj
}

.hg_chain_adj <- function() {
  # A-B-C (chain, no triangle)
  adj <- matrix(0L, 3L, 3L)
  rownames(adj) <- colnames(adj) <- c("A", "B", "C")
  adj[1, 2] <- adj[2, 1] <- 1L
  adj[2, 3] <- adj[3, 2] <- 1L
  adj
}

# Structure ----------------------------------------------------------------

test_that("hypergraph_cliques returns a net_hg with required fields", {
  hg <- hypergraph_cliques(.hg_triangle_adj(), p = 1, max_size = 3L)
  expect_s3_class(hg, "net_hg")
  expect_named(hg, c("hyperedges", "incidence", "nodes", "n_nodes",
                     "n_hyperedges", "size_distribution", "params"))
  expect_type(hg$hyperedges, "list")
  expect_true(is.matrix(hg$incidence))
  expect_equal(dim(hg$incidence), c(3L, hg$n_hyperedges))
  expect_identical(hg$nodes, c("A", "B", "C"))
})

# Triangle, p = 1, include_pairwise = TRUE ---------------------------------

test_that("single triangle p=1 yields 1 three-edge + 3 two-edges", {
  hg <- hypergraph_cliques(.hg_triangle_adj(), p = 1, include_pairwise = TRUE)
  expect_equal(hg$n_hyperedges, 4L)
  sizes <- vapply(hg$hyperedges, length, integer(1))
  expect_equal(sort(sizes), c(2L, 2L, 2L, 3L))
  # incidence column sums = hyperedge sizes
  expect_equal(unname(colSums(hg$incidence)), unname(sizes))
})

# Triangle, p = 0 ---------------------------------------------------------

test_that("p=0 drops all higher-order, keeps pairwise", {
  hg <- hypergraph_cliques(.hg_triangle_adj(), p = 0, include_pairwise = TRUE)
  expect_equal(hg$n_hyperedges, 3L)
  expect_true(all(vapply(hg$hyperedges, length, integer(1)) == 2L))
})

# Triangle, p = 1, include_pairwise = FALSE -------------------------------

test_that("include_pairwise=FALSE keeps only k>=3 hyperedges", {
  hg <- hypergraph_cliques(.hg_triangle_adj(), p = 1, include_pairwise = FALSE)
  expect_equal(hg$n_hyperedges, 1L)
  expect_equal(length(hg$hyperedges[[1]]), 3L)
  expect_equal(sort(hg$hyperedges[[1]]), 1:3)
})

# No triangles ------------------------------------------------------------

test_that("triangle-free network yields only 2-hyperedges", {
  hg <- hypergraph_cliques(.hg_chain_adj(), p = 1, max_size = 3L)
  expect_true(all(vapply(hg$hyperedges, length, integer(1)) == 2L))
  expect_equal(hg$n_hyperedges, 2L)
})

test_that("triangle-free + include_pairwise=FALSE yields empty hypergraph", {
  hg <- hypergraph_cliques(.hg_chain_adj(), p = 1,
                         include_pairwise = FALSE, max_size = 3L)
  expect_equal(hg$n_hyperedges, 0L)
  expect_equal(ncol(hg$incidence), 0L)
  expect_equal(nrow(hg$incidence), 3L)
  expect_length(hg$hyperedges, 0)
})

# Reproducibility ---------------------------------------------------------

test_that("seed gives reproducible sampling at intermediate p", {
  adj <- .hg_two_triangles_adj()
  hg1 <- hypergraph_cliques(adj, p = 0.5, seed = 42L)
  hg2 <- hypergraph_cliques(adj, p = 0.5, seed = 42L)
  expect_identical(hg1$hyperedges, hg2$hyperedges)
})

test_that("different seeds give (probably) different samples", {
  skip_on_cran()
  adj <- .hg_two_triangles_adj()
  # 2 triangles independently sampled at p=0.5: 4 outcomes,
  # only a 1/4 chance of matching by accident.
  set.seed(NULL)
  outcomes <- replicate(20, {
    hg1 <- hypergraph_cliques(adj, p = 0.5, seed = sample.int(1e6, 1))
    hg2 <- hypergraph_cliques(adj, p = 0.5, seed = sample.int(1e6, 1))
    identical(hg1$hyperedges, hg2$hyperedges)
  })
  # Out of 20 random pairs, at least one should differ.
  expect_false(all(outcomes))
})

# Incidence matrix structure ----------------------------------------------

test_that("incidence rows index nodes, columns index hyperedges", {
  hg <- hypergraph_cliques(.hg_two_triangles_adj(), p = 1)
  expect_equal(rownames(hg$incidence), hg$nodes)
  expect_equal(ncol(hg$incidence), hg$n_hyperedges)
  # node A (idx 1) belongs only to A-B, A-C edges and the A-B-C triangle
  a_membership <- which(hg$incidence["A", ] == 1L)
  for (j in a_membership) {
    expect_true(1L %in% hg$hyperedges[[j]])
  }
})

# Size distribution -------------------------------------------------------

test_that("size distribution matches hyperedge sizes", {
  hg <- hypergraph_cliques(.hg_two_triangles_adj(), p = 1, max_size = 3L)
  expect_equal(hg$size_distribution[["size_2"]], 6L)
  expect_equal(hg$size_distribution[["size_3"]], 2L)
})

# Higher max_size includes 4-cliques --------------------------------------

test_that("max_size = 4 includes 4-cliques", {
  # K4: complete graph on 4 nodes => one 4-clique, four 3-cliques, six 2-edges
  adj <- matrix(1L, 4L, 4L); diag(adj) <- 0L
  rownames(adj) <- colnames(adj) <- c("A", "B", "C", "D")
  hg <- hypergraph_cliques(adj, p = 1, max_size = 4L, include_pairwise = TRUE)
  sizes <- vapply(hg$hyperedges, length, integer(1))
  expect_equal(sum(sizes == 2L), 6L)
  expect_equal(sum(sizes == 3L), 4L)
  expect_equal(sum(sizes == 4L), 1L)
})

# Input flexibility -------------------------------------------------------

test_that("accepts a netobject", {
  adj <- .hg_two_triangles_adj()
  net <- .wrap_netobject(adj * 1.0, method = "manual", directed = FALSE)
  hg <- hypergraph_cliques(net, p = 1)
  expect_s3_class(hg, "net_hg")
  expect_equal(hg$n_nodes, 6L)
})

test_that("accepts a simplicial_complex", {
  adj <- .hg_two_triangles_adj()
  sc <- simplicial(adj, type = "clique", max_dim = 2L)
  hg <- hypergraph_cliques(sc, p = 1)
  expect_s3_class(hg, "net_hg")
  expect_equal(hg$n_nodes, 6L)
  expect_true(any(vapply(hg$hyperedges, length, integer(1)) == 3L))
})

# Input validation --------------------------------------------------------

test_that("rejects out-of-range p", {
  expect_error(hypergraph_cliques(.hg_triangle_adj(), p = -0.1))
  expect_error(hypergraph_cliques(.hg_triangle_adj(), p =  1.1))
})

test_that("rejects max_size < 2", {
  expect_error(hypergraph_cliques(.hg_triangle_adj(), max_size = 1L))
})

test_that("rejects bad input type", {
  expect_error(hypergraph_cliques("not a network"),
               "netobject, cograph_network")
})

# Print/summary methods don't error --------------------------------------

test_that("print and summary methods run without error", {
  hg <- hypergraph_cliques(.hg_two_triangles_adj(), p = 1)
  expect_invisible(print(hg))
  s <- summary(hg)
  expect_s3_class(s, "data.frame")
  expect_setequal(names(s), c("node", "degree"))
})

test_that("print/summary handle empty hypergraph", {
  hg <- hypergraph_cliques(.hg_chain_adj(), p = 1,
                         include_pairwise = FALSE)
  expect_invisible(print(hg))
  s <- summary(hg)
  expect_s3_class(s, "data.frame")
})

test_that("hg_get(what = 'nodes') reports one row per node", {
  df <- data.frame(
    member = c("a", "b", "c", "b", "c", "d"),
    session = c("s1", "s1", "s1", "s2", "s2", "s2")
  )
  hg <- hypergraph_membership(df, node = "member", hyperedge = "session")
  nodes <- hg_get(hg, what = "nodes")
  expect_identical(names(nodes), c("node", "degree"))
  expect_identical(nodes$node, c("a", "b", "c", "d"))
  expect_identical(nodes$degree, c(1L, 2L, 2L, 1L))
  by_degree <- hg_get(hg, what = "nodes", sort_by = "degree", top = 2)
  expect_identical(by_degree$node, c("b", "c"))
  sparse <- hypergraph_membership(df, node = "member", hyperedge = "session",
                             sparse = TRUE)
  sparse_nodes <- hg_get(sparse, what = "nodes")
  expect_identical(sparse_nodes, nodes)
  # planted blocks ride along
  P <- matrix(c(.5, .05, .05, .5), 2, 2)
  sbm <- random_hypergraph("sbm", P = P, block_sizes = c(3, 3), d = 2, seed = 1)
  sbm_nodes <- hg_get(sbm, what = "nodes")
  expect_identical(names(sbm_nodes), c("node", "degree", "block"))
  expect_identical(sbm_nodes$block, rep(1:2, each = 3))
})

test_that("hg_get(what = 'memberships') lists every incidence cell", {
  dfw <- data.frame(person = c("A", "B", "A", "A", "B"),
                    grp = c("g1", "g1", "g1", "g2", "g2"),
                    n = c(2, 5, 3, 1, 4), stringsAsFactors = FALSE)
  hw <- hypergraph_membership(dfw, node = "person", hyperedge = "grp", weight = "n")
  cells <- hg_get(hw, what = "memberships")
  expect_identical(names(cells), c("node", "hyperedge", "weight"))
  expect_identical(cells$node, c("A", "B", "A", "B"))
  expect_identical(cells$hyperedge, c("g1", "g1", "g2", "g2"))
  expect_equal(cells$weight, c(5, 5, 1, 4))
  heaviest <- hg_get(hw, what = "memberships", sort_by = "weight", top = 1)
  expect_identical(heaviest$hyperedge, "g1")
  # INVARIANT: the table is the incidence matrix in long form, dense or sparse
  sparse <- hypergraph_membership(dfw, node = "person", hyperedge = "grp",
                             weight = "n", sparse = TRUE)
  sparse_cells <- hg_get(sparse, what = "memberships")
  expect_equal(sparse_cells, cells)
  expect_equal(sum(cells$weight), sum(hw$incidence))
  binary <- hypergraph_membership(dfw, node = "person", hyperedge = "grp")
  binary_cells <- hg_get(binary, what = "memberships")
  expect_equal(binary_cells$weight, rep(1, 4))
})

# --- separator: a delimited membership column --------------------------------

test_that("separator reproduces a hand-rolled explode exactly", {
  wide <- data.frame(
    group = c("g1", "g2", "g3"),
    members = c("a;b;c", "b ; c ;d", "d;;e"),
    stringsAsFactors = FALSE
  )
  parts <- lapply(strsplit(wide$members, ";"), \(x) {
    x <- trimws(x)
    x[nzchar(x)]
  })
  long <- wide[rep(seq_len(nrow(wide)), lengths(parts)), "group", drop = FALSE]
  long$members <- unlist(parts, use.names = FALSE)
  rownames(long) <- NULL

  by_hand <- hypergraph_membership(long, node = "members", hyperedge = "group")
  one_call <- hypergraph_membership(wide, node = "members", hyperedge = "group",
                               separator = ";")
  expect_identical(unname(as.matrix(one_call$incidence)),
                   unname(as.matrix(by_hand$incidence)))
  expect_identical(hg_edges(one_call), hg_edges(by_hand))
})

test_that("separator drops empty members and trims whitespace", {
  hg <- hypergraph_membership(
    data.frame(group = "g1", members = " a ;; b ;  "),
    node = "members", hyperedge = "group", separator = ";")
  expect_identical(sort(hg$nodes), c("a", "b"))
})

test_that("separator rejects bad input by class", {
  wide <- data.frame(group = "g1", members = "a;b")
  expect_error(hypergraph_membership(wide, node = "members", hyperedge = "group",
                                separator = c(";", ",")),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_membership(wide, node = "nope", hyperedge = "group",
                                separator = ";"),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_membership(data.frame(group = "g1", members = ";;"),
                                node = "members", hyperedge = "group",
                                separator = ";"),
               class = "hypergraphs_bad_input")
})

test_that("hypergraph_cliques() refuses a Vietoris-Rips type by class", {
  m <- matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3, 3,
              dimnames = list(letters[1:3], letters[1:3]))
  expect_error(hypergraph_cliques(m, type = "vr"), class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(m, type = "rips"),
               class = "hypergraphs_bad_input")
})

test_that("summary() reads a sparse incidence like a dense one (R09)", {
  d <- data.frame(node = c("a", "b", "b", "c"), edge = c("x", "x", "y", "y"))
  nodes <- c("a", "b", "c", "z")
  dense <- hypergraph_membership(d, node = "node", hyperedge = "edge", nodes = nodes)
  sparse <- hypergraph_membership(d, node = "node", hyperedge = "edge", nodes = nodes,
                             sparse = TRUE)
  expect_output(dense_degrees <- summary(dense))
  expect_output(sparse_degrees <- summary(sparse))
  expect_identical(sparse_degrees, dense_degrees)
  expect_identical(dense_degrees$degree, c(1L, 2L, 1L, 0L))
  no_edges <- .thg_empty_hypergraph(c("a", "b"), sparse = TRUE)
  expect_output(empty_degrees <- summary(no_edges))
  expect_identical(empty_degrees$degree, rep(0L, no_edges$n_nodes))
})

test_that("matrix labels are identities: reordered, never overwritten (R19)", {
  m <- matrix(c(0, 1, 1, 0), 2, dimnames = list(c("a", "b"), c("b", "a")))
  # under the original labels the 1s are a-a and b-b: no edge between a and b
  expect_identical(hypergraph_cliques(m)$n_hyperedges, 0L)
  aligned <- m[, c("a", "b")]
  expect_identical(hypergraph_cliques(m), hypergraph_cliques(aligned))
  tri <- .hg_triangle_adj()
  perm <- tri[, rev(colnames(tri))]
  expect_identical(hypergraph_cliques(perm), hypergraph_cliques(tri))
  disjoint <- matrix(0, 2, 2, dimnames = list(c("a", "b"), c("c", "d")))
  expect_error(hypergraph_cliques(disjoint), class = "hypergraphs_bad_input")
  duplicated_names <- matrix(0, 2, 2, dimnames = list(c("a", "a"), c("a", "a")))
  expect_error(hypergraph_cliques(duplicated_names), class = "hypergraphs_bad_input")
  partial <- matrix(0, 2, 2, dimnames = list(c("a", NA), c("a", NA)))
  expect_error(hypergraph_cliques(partial), class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(matrix(0, 2, 3)), class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(matrix(c(0, Inf, Inf, 0), 2)),
               class = "hypergraphs_bad_input")
})

test_that("hypergraph_cliques() refuses out-of-range arguments with a class", {
  m <- .hg_triangle_adj()
  expect_error(hypergraph_cliques(m, p = 2), class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(m, p = NA), class = "hypergraphs_bad_input")
  # a fraction is refused, never truncated to 2
  expect_error(hypergraph_cliques(m, max_size = 2.5),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(m, include_pairwise = NA),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(m, threshold = "a"),
               class = "hypergraphs_bad_input")
  expect_error(hypergraph_cliques(list(1)), class = "hypergraphs_bad_input")
})

test_that("a simplicial complex input gives the network's hyperedges", {
  m <- .hg_triangle_adj()
  expect_identical(hypergraph_cliques(simplicial(m))$hyperedges,
                   hypergraph_cliques(m)$hyperedges)
})

test_that("print() of an empty or dual hypergraph names its source cleanly", {
  empty <- hypergraph_cliques(matrix(0, 2, 2, dimnames = list(c("a", "b"), c("a", "b"))))
  out <- capture.output(print(empty))
  expect_identical(out[[1L]], "Hypergraph: 2 nodes, 0 hyperedges")
  hg <- hypergraph_membership(data.frame(n = c("a", "b", "b"), e = c("x", "x", "y")),
                         node = "n", hyperedge = "e")
  expect_true(any(grepl("^Source: dual", capture.output(print(dual_hypergraph(hg))))))
})

test_that("hg_get() on a net_hg refuses an unknown sort_by on every table", {
  hg <- hypergraph_membership(data.frame(n = c("a", "b", "b"), e = c("x", "x", "y")),
                         node = "n", hyperedge = "e")
  expect_error(hg_get(hg, what = "nodes", sort_by = "size"),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(hg, what = "memberships", sort_by = "degree"),
               class = "hypergraphs_bad_input")
  expect_identical(hg_get(hg, what = "nodes", sort_by = "degree")$node,
                   c("b", "a"))
})

test_that("summary() of a hypergraph counts the distinct sets", {
  skip_on_cran()
  membership <- data.frame(
    node = c("a", "b", "c", "a", "b", "c", "c", "d"),
    hyperedge = c(1, 1, 1, 2, 2, 2, 3, 3))
  hg <- hypergraph(membership, node = "node", hyperedge = "hyperedge")
  expect_output(summary(hg), "Hyperedges:    3")
  expect_output(summary(hg), "Distinct sets: 2")
})
