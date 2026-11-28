# hypergraphs imports Nestimate (ROADMAP Phase 0b), so both namespaces load in
# every session. Nestimate keeps its hypergraph verbs and the net_hypergraph
# class; hypergraphs' hypergraph verbs are hg_* and its class is net_hg. These
# guards fail if an export or an S3 registration reintroduces a collision.

nestimate_hypergraph_names <- c(
  "build_hypergraph", "bipartite_groups", "hypergraph_centrality",
  "hypergraph_measures", "hypergraph_laplacian", "hypergraph_cluster",
  "hypergraph_transduction", "clique_expansion"
)

test_that("no export reuses a Nestimate hypergraph verb name", {
  exports <- getNamespaceExports("hypergraphs")
  expect_length(intersect(exports, nestimate_hypergraph_names), 0L)
  # the constructors share the prefix hypergraph_ with Nestimate's verbs; only
  # the exact names are kept apart
  expect_true(all(c("hypergraph_membership", "hypergraph_temporal",
                    "hypergraph_window", "hypergraph_cliques") %in% exports))
})

test_that("no S3 method is registered on Nestimate's hypergraph classes", {
  methods <- getNamespaceInfo("hypergraphs", "S3methods")[, 3L]
  expect_length(grep("\\.net_hypergraph", methods, value = TRUE), 0L)
  expect_length(grep("\\.hypergraph_measures$", methods, value = TRUE), 0L)
})

test_that("hypergraph constructors return net_hg", {
  hg <- hypergraph_membership(data.frame(p = c("a", "b", "c", "a"),
                                    g = c("x", "x", "y", "y")),
                         node = "p", hyperedge = "g")
  expect_s3_class(hg, "net_hg")
  expect_false(inherits(hg, "net_hypergraph"))
})

test_that("no hypergraphs export shares a name with a Nestimate export", {
  ours <- getNamespaceExports("hypergraphs")
  theirs <- getNamespaceExports("Nestimate")
  expect_length(intersect(ours, theirs), 0L)
})

test_that("constructors are nouns and no build_* or hon_* export remains", {
  exports <- getNamespaceExports("hypergraphs")
  expect_length(grep("^build_", exports, value = TRUE), 0L)
  expect_length(grep("^hon_", exports, value = TRUE), 0L)
  expect_true(all(c("hon", "honem", "mogen", "simplicial", "markov_order",
                    "memory", "hg_get") %in%
                    exports))
  gone <- c("bootstrap_hon", "compare_hon", "hon_centrality",
            "hon_communities", "wasserstein_distance", "markov_order_test",
            "markov_stability", "path_dependence", "persistent_homology",
            "persistence_landscape", "bottleneck_distance", "betti_numbers",
            "euler_characteristic", "q_analysis", "simplicial_degree",
            "verify_simplicial", "mogen_transitions", "path_counts",
            "pathways")
  expect_length(intersect(exports, gone), 0L)
})
