# The density of a hypergraph whose vertex count times hyperedge count passes the integer limit.

test_that("density is finite and exact when n * m passes the integer limit", {
  n_edges <- 50000L
  # 50,000 hyperedges of size 1 or 2 over 50,001 vertices: n * m is about 2.5e9 > .Machine$integer.max
  sizes <- rep(c(1L, 2L), length.out = n_edges)
  members <- data.frame(edge = rep(sprintf("e%d", seq_len(n_edges)), sizes),
                        node = sprintf("v%d", seq_len(sum(sizes)) %% 50001L))
  hg <- hypergraph_membership(members, node = "node", hyperedge = "edge", sparse = TRUE)
  expect_gt(as.numeric(hg$n_nodes) * hg$n_hyperedges, .Machine$integer.max)
  summary <- expect_no_warning(hg_measures(hg, what = "summary"))
  density <- summary$value[summary$measure == "density"]
  edge_sizes <- hg_measures(hg, what = "edges")$size
  expect_true(is.finite(density))
  expect_equal(density, sum(edge_sizes) / (as.numeric(hg$n_nodes) * hg$n_hyperedges), tolerance = 1e-12)
  # The engine's own helper on integer counts agrees.
  expect_equal(.hg_density(edge_sizes, hg$n_nodes), density, tolerance = 1e-12)
})
