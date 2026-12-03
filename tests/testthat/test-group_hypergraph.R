# group_hypergraph() is another name for hypergraph_membership(): it was
# removed in 0.7.21 and restored because scripts used it (Prova PRV-89).

.gh_membership <- data.frame(
  author = c("Ana", "Ben", "Cai", "Ben", "Cai", "Dee"),
  paper  = c("p1", "p1", "p1", "p2", "p2", "p2")
)

test_that("group_hypergraph() is hypergraph_membership()", {
  expect_identical(group_hypergraph, hypergraph_membership)
  expect_true("group_hypergraph" %in% getNamespaceExports("hypergraphs"))
  expect_false("group_hypergraph" %in% getNamespaceExports("Nestimate"))
})

test_that("group_hypergraph() builds the same hypergraph, without a warning", {
  skip_on_cran()
  expect_no_warning(
    hg <- group_hypergraph(.gh_membership, node = "author", hyperedge = "paper")
  )
  expect_identical(
    hg,
    hypergraph_membership(.gh_membership, node = "author", hyperedge = "paper")
  )
  expect_identical(
    group_hypergraph(.gh_membership, "author", "paper"),
    hg
  )
})

test_that("group_hypergraph() raises the errors of hypergraph_membership()", {
  skip_on_cran()
  expect_error(
    group_hypergraph(.gh_membership, node = "nope", hyperedge = "paper"),
    class = "hypergraphs_bad_input"
  )
})
