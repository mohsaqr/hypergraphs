# hypergraph_membership(threshold =) on a data frame (Prova FR-4): a
# (node, hyperedge) pair whose summed `weight` is below the threshold is no
# membership, as a topic below the threshold is absent from a document.

.thr_table <- data.frame(
  node      = c("a", "a", "b", "c", "a", "b"),
  hyperedge = c("x", "x", "x", "x", "y", "y"),
  value     = c(0.3, 0.2, 0.1, 0.4, 0.05, 0.9)
)

test_that("pairs below the threshold are dropped; kept weights are summed", {
  skip_on_cran()
  hg <- hypergraph_membership(.thr_table, node = "node", hyperedge = "hyperedge",
                              weight = "value", threshold = 0.2)
  # by hand: x holds a (0.3 + 0.2 = 0.5) and c (0.4), b (0.1) is below;
  # y holds b (0.9), a (0.05) is below
  expected <- matrix(c(0.5, 0, 0.4, 0, 0.9, 0), nrow = 3L,
                     dimnames = list(c("a", "b", "c"), c("x", "y")))
  expect_equal(hg$incidence, expected)
  expect_identical(hg$params$threshold, 0.2)
  # a summed pair reaches the threshold although no single row does
  pooled <- hypergraph_membership(.thr_table, node = "node",
                                  hyperedge = "hyperedge", weight = "value",
                                  threshold = 0.45)
  expect_equal(pooled$incidence["a", "x"], 0.5)
  expect_false("y" %in% colnames(pooled$incidence) &&
                 pooled$incidence["a", "y"] > 0)
})

test_that("without threshold the result is unchanged", {
  skip_on_cran()
  hg <- hypergraph_membership(.thr_table, node = "node", hyperedge = "hyperedge",
                              weight = "value")
  expect_null(hg$params$threshold)
  expect_equal(sum(hg$incidence > 0), 5L)
})

test_that("a share table gives the sets the topic model gives", {
  skip_on_cran()
  corpus <- c(a = "soup salt onion soup broth", b = "salt soup broth onion",
              c = "stars sky moon night", d = "sky stars night moon moon",
              e = "soup stars salt sky night broth",
              f = "onion salt stars broth", g = "train rail track station",
              h = "rail station train ticket", i = "soup train salt rail")
  half <- rep(c("first", "second"), c(5, 4))
  hg <- text_hypergraph(data.frame(id = names(corpus), text = unname(corpus),
                                   half = half),
                        column = "text", id = "id")
  fit <- hg_topics(hg, k = 3, nstart = 2, seed = 1)
  shares <- hg_get(fit, what = "shares")
  shares$half <- half[match(shares$node, names(corpus))]
  from_model <- hypergraph_membership(fit, threshold = 0.2, group = "half",
                                      top = Inf)
  from_table <- group_hypergraph(shares, node = "topic", hyperedge = "node",
                                 weight = "share", threshold = 0.2,
                                 group = "half", top = Inf)
  expect_identical(hg_get(from_table, what = "sets"),
                   hg_get(from_model, what = "sets"))
  expect_identical(from_table$incidence, from_model$incidence)
})

test_that("a higher threshold never adds a membership", {
  skip_on_cran()
  thresholds <- c(0.05, 0.1, 0.2, 0.4, 0.9)
  members <- vapply(thresholds, \(t) {
    hg <- hypergraph_membership(.thr_table, node = "node",
                                hyperedge = "hyperedge", weight = "value",
                                threshold = t)
    sum(hg$incidence > 0)
  }, integer(1))
  expect_false(is.unsorted(rev(members)))
  expect_identical(members, c(5L, 4L, 3L, 3L, 1L))
})

test_that("threshold refuses what it cannot read", {
  skip_on_cran()
  expect_error(
    hypergraph_membership(.thr_table, node = "node", hyperedge = "hyperedge",
                          threshold = 0.2),
    class = "hypergraphs_bad_input"
  )
  expect_error(
    hypergraph_membership(.thr_table, node = "node", hyperedge = "hyperedge",
                          weight = "value", threshold = 0),
    class = "hypergraphs_bad_input"
  )
  expect_error(
    hypergraph_membership(.thr_table, node = "node", hyperedge = "hyperedge",
                          weight = "value", threshold = 5),
    class = "hypergraphs_empty_result"
  )
  # in counted sets `weight` still needs `threshold`
  expect_error(
    hypergraph_membership(.thr_table, node = "node", hyperedge = "hyperedge",
                          weight = "value", top = Inf),
    class = "hypergraphs_bad_input"
  )
})

test_that("a missing weight drops its row with a classed warning", {
  skip_on_cran()
  with_na <- rbind(.thr_table,
                   data.frame(node = "c", hyperedge = "y", value = NA))
  expect_warning(
    hg <- hypergraph_membership(with_na, node = "node", hyperedge = "hyperedge",
                                weight = "value", threshold = 0.2),
    class = "hypergraphs_dropped_rows"
  )
  expect_equal(hg$incidence["c", "y"], 0)
})
