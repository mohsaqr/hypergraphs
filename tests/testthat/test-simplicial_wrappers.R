testthat::skip_on_cran()

# ---- Simplicial wrappers ----
#
# simplicial(), hg_homology(), hg_landscape(), hg_bottleneck(), hg_betti(),
# hg_euler(), hg_qanalysis() and hg_degree(), checked on values worked by hand.
# Agreement with the direct Nestimate call is local only:
# local_testing_and_equivalence/test-equiv-wrappers-nestimate.R.

.sw_mat <- function(seed = 1L, n = 7L) {
  set.seed(seed)
  m <- matrix(stats::runif(n * n), n, n)
  m <- (m + t(m)) / 2
  diag(m) <- 0
  dimnames(m) <- list(letters[seq_len(n)], letters[seq_len(n)])
  m
}

test_that("simplicial() builds each type", {
  # a triangle: three nodes, three edges, one face
  triangle <- matrix(0.6, 3, 3, dimnames = list(letters[1:3], letters[1:3]))
  diag(triangle) <- 0
  full <- simplicial(triangle, threshold = 0.5)
  expect_s3_class(full, "simplicial_complex")
  expect_identical(full$n_simplices, 7L)
  # above the weights, only the nodes are left
  expect_identical(simplicial(triangle, threshold = 0.7)$n_simplices, 3L)
  m <- .sw_mat()
  # a lower threshold never removes a simplex
  expect_gte(simplicial(m, threshold = 0.3)$n_simplices,
             simplicial(m, threshold = 0.5)$n_simplices)
  d <- 1 - m
  diag(d) <- 0
  expect_s3_class(simplicial(d, type = "vr", max_scale = 0.6), "simplicial_complex")
  # three points: p-q and p-r at distance 1, q-r at sqrt(2)
  points <- matrix(c(0, 0, 1, 0, 0, 1), 3L, byrow = TRUE,
                   dimnames = list(c("p", "q", "r"), c("x", "y")))
  near <- simplicial(points, type = "vr", max_scale = 1.2)
  expect_identical(near$type, "vr")
  expect_identical(near$n_simplices, 5L)
  expect_identical(simplicial(points, type = "vr", max_scale = 1.5)$n_simplices, 7L)
  seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
               c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
  h <- hon(seqs, max_order = 2L)
  pathway <- simplicial(h, type = "pathway")
  expect_s3_class(pathway, "simplicial_complex")
  # b's next state depends on what came before it: the pathways a b -> c and
  # x b -> d are two triangles sharing b, so 5 nodes, 6 edges and 2 faces
  expect_identical(pathway$n_simplices, 13L)
  expect_identical(pathway$nodes, c("a", "b", "c", "d", "x"))
  faces <- hg_get(pathway)
  expect_setequal(faces$members[faces$dimension == 2L], c("a, b, c", "b, d, x"))
  expect_setequal(faces$members[faces$dimension == 1L],
                  c("a, b", "a, c", "b, c", "b, d", "b, x", "d, x"))
  net <- Nestimate::build_network(.ho_wide_sequences(seqs), method = "relative")
  expect_s3_class(simplicial(net, threshold = 0.2), "simplicial_complex")
})

test_that("the measures of a complex follow from its simplices", {
  # a triangle: three nodes, three edges, one face
  triangle <- matrix(0.6, 3, 3, dimnames = list(letters[1:3], letters[1:3]))
  diag(triangle) <- 0
  solid <- simplicial(triangle, threshold = 0.5)
  # a filled triangle: one component, no loop, Euler 3 - 3 + 1
  expect_equal(unname(hg_betti(solid)), c(1, 0, 0))
  expect_equal(hg_euler(solid), 1)
  # each node: itself, two edges, the face
  by_node <- hg_degree(solid)
  expect_equal(by_node$d1, rep(2, 3L))
  expect_equal(by_node$d2, rep(1, 3L))
  expect_equal(by_node$total, rep(3, 3L))
  # normalized, each count is divided by what is possible for 3 nodes:
  # 2 of 2 edges and 1 of 1 face, so every node is at 1 and 1
  normalized <- hg_degree(solid, normalized = TRUE)
  expect_equal(normalized$d1, rep(1, 3L))
  expect_equal(normalized$d2, rep(1, 3L))
  expect_equal(normalized$total, rep(2, 3L))
  sc <- simplicial(.sw_mat(), threshold = 0.4)
  expect_s3_class(hg_qanalysis(sc), "q_analysis")
  degree <- hg_degree(sc, normalized = TRUE)
  # with 7 nodes a node can sit in choose(6, k) k-simplices
  raw <- hg_degree(sc)
  expect_identical(degree$node, raw$node)
  expect_equal(degree$d1, raw$d1 / 6)
  expect_equal(degree$d2, raw$d2 / choose(6, 2))
  expect_equal(degree$d3, raw$d3 / choose(6, 3))
  expect_equal(degree$d4, raw$d4 / choose(6, 4))
  expect_identical(hg_get(sc, what = "degree", normalized = TRUE), degree)
  expect_identical(hg_get(sc, what = "degree", top = 2L),
                   utils::head(hg_degree(sc), 2L))
  expect_error(hg_degree(list()), class = "hypergraphs_bad_input")
})

test_that("hg_homology, hg_landscape and hg_bottleneck keep their invariants", {
  m <- .sw_mat()
  ph <- hg_homology(m, n_steps = 8L, max_dim = 2L)
  expect_s3_class(ph, "persistent_homology")
  d <- 1 - m
  diag(d) <- 0
  expect_s3_class(hg_homology(d, type = "vr", max_scale = 0.7), "persistent_homology")
  levels3 <- hg_landscape(ph, k_max = 3L, dimension = 0L)
  expect_s3_class(levels3, "persistence_landscape")
  # three landscape functions on one grid of 200 points, peaks pinned for this
  # fixture and falling with k
  grid <- hg_get(levels3)
  expect_identical(as.vector(table(grid$k)), c(200L, 200L, 200L))
  peaks <- as.vector(tapply(grid$value, grid$k, max))
  expect_equal(peaks, c(0.163234397385798, 0.138501912933405, 0.0656383179225279),
               tolerance = 1e-10)
  # two points at distance 0.8: one bar from 0 to 0.8, whose tent peaks at 0.4
  apart <- matrix(c(0, 0.8, 0.8, 0), 2L, dimnames = list(c("a", "b"), c("a", "b")))
  tent <- hg_landscape(hg_homology(apart, type = "vr", max_scale = 1, max_dim = 1L),
                       k_max = 1L, dimension = 0L)
  expect_equal(max(hg_get(tent)$value), 0.4, tolerance = 0.03)
  ph2 <- hg_homology(.sw_mat(2L), n_steps = 8L, max_dim = 2L)
  # one bar each, born at the weight and dying at 0: moving 0.5 onto 0.8 costs
  # 0.3, less than sending them to the diagonal (0.25 and 0.4)
  pair <- function(w) {
    matrix(c(0, w, w, 0), 2L, dimnames = list(c("a", "b"), c("a", "b")))
  }
  expect_equal(unname(hg_bottleneck(hg_homology(pair(0.5), n_steps = 20L, max_dim = 1L),
                                    hg_homology(pair(0.8), n_steps = 20L, max_dim = 1L))),
               0.3)
  # a distance: positive between different diagrams, symmetric, 0 to itself
  expect_true(all(hg_bottleneck(ph, ph2) > 0))
  expect_equal(hg_bottleneck(ph, ph2), hg_bottleneck(ph2, ph))
  expect_equal(hg_bottleneck(ph, ph2, dimension = 0L),
               hg_bottleneck(ph2, ph, dimension = 0L))
  self <- hg_bottleneck(ph, ph)
  expect_equal(unname(self), rep(0, length(self)))
})

test_that("simplicial(type = \"window\") is the co-occurrence complex of windows", {
  seqs <- list(c("a", "b", "c", "a", "b", "c"), c("a", "b", "d", "a", "b", "d"),
               c("c", "d", "e", "c"))
  sc <- simplicial(seqs, type = "window", window = 3L)
  expect_s3_class(sc, "simplicial_complex")
  expect_identical(sc$type, "window")
  keys <- vapply(sc$simplices, \(s) paste(sort(sc$nodes[s]), collapse = ","),
                 character(1L))
  # closed under subsets: every face of every simplex is present
  faces <- unique(unlist(lapply(sc$simplices, \(s) {
    unlist(lapply(seq_along(s), \(k) combn(sort(sc$nodes[s]), k,
                                           \(x) paste(x, collapse = ","))))
  })))
  expect_setequal(keys, faces)
  # the window sets: {a,b,c}, {a,b,d}, {c,d,e} and their faces
  expect_true(all(c("a,b,c", "a,b,d", "c,d,e") %in% keys))
  expect_false("a,c,d" %in% keys)
  expect_identical(max(lengths(sc$simplices)), 3L)       # window - 1 = dim 2
  # min_count keeps only sets seen often enough; monotone
  strict <- simplicial(seqs, type = "window", window = 3L, min_count = 3L)
  expect_lte(strict$n_simplices, sc$n_simplices)
  expect_false("c,d,e" %in% vapply(strict$simplices, \(s)
    paste(sort(strict$nodes[s]), collapse = ","), character(1L)))
  # Euler-Poincare holds on the result
  expect_equal(hg_euler(sc), sum((-1)^(seq_along(hg_betti(sc)) - 1L) *
                                       hg_betti(sc)))
  # long input gives the same complex
  long <- data.frame(id = rep(c("s1", "s2", "s3"), c(6, 6, 4)),
                     t = c(1:6, 1:6, 1:4), code = unlist(seqs))
  expect_identical(simplicial(long, type = "window", window = 3L, actor = "id",
                              action = "code", time = "t"), sc)
  expect_error(simplicial(seqs, type = "window", window = 1L))
  expect_error(simplicial(seqs, type = "window", min_count = 0))
})

test_that("a window complex prints its construction and counts", {
  sc <- simplicial(list(c("a", "b", "c", "a", "b")), type = "window")
  expect_output(print(sc), "Window co-occurrence complex \\(window = 3, min_count = 1\\)")
  expect_output(print(sc), "Betti")
  expect_invisible(print(sc))
})

test_that("direction = 'both' joins a pair only when both weights reach threshold", {
  w <- matrix(c(0,   0.5, 0.5, 0,
                0.5, 0,   0.1, 0.5,
                0.5, 0.5, 0,   0.5,
                0,   0.5, 0.5, 0), 4, byrow = TRUE,
              dimnames = list(letters[1:4], letters[1:4]))
  keys <- function(sc) vapply(sc$simplices, \(s) paste(sort(sc$nodes[s]), collapse = ","),
                              character(1L))
  either <- simplicial(w, threshold = 0.3)
  both <- simplicial(w, threshold = 0.3, direction = "both")
  # b -> c is 0.1, c -> b is 0.5: joined by "either", not by "both"
  expect_true("b,c" %in% keys(either))
  expect_false("b,c" %in% keys(both))
  expect_true("a,b,c" %in% keys(either))
  expect_false("a,b,c" %in% keys(both))
  expect_true(all(keys(both) %in% keys(either)))               # "both" is a subcomplex
  expect_identical(simplicial(w, direction = "either"), simplicial(w))  # default unchanged
  expect_error(simplicial(w, direction = "sideways"))
  expect_error(simplicial(1:3, threshold = 0.3, direction = "both"),
               class = "hypergraphs_bad_input")
})

test_that("hg_homology() of a window complex follows the count filtration", {
  set.seed(4)
  seqs <- lapply(1:25, \(i) sample(c("a", "b", "c", "d", "e"), 12, replace = TRUE,
                                   prob = c(.3, .25, .2, .15, .1)))
  sc <- simplicial(seqs, type = "window", window = 3L)
  expect_length(sc$count, sc$n_simplices)
  # counts are monotone: a face is never rarer than a simplex containing it
  keys <- vapply(sc$simplices, \(s) paste(sort(s), collapse = ","), "")
  ok <- vapply(seq_along(sc$simplices), \(i) {
    s <- sc$simplices[[i]]
    if (length(s) < 2L) return(TRUE)
    faces <- lapply(seq_along(s), \(j) paste(sort(s[-j]), collapse = ","))
    all(sc$count[match(unlist(faces), keys)] >= sc$count[i])
  }, logical(1L))
  expect_true(all(ok))
  ph <- hg_homology(sc, max_dim = 2L)
  curve <- hg_get(ph, what = "betti")
  # at every count t the curve equals the Betti numbers of the complex built
  # with min_count = t (an independent code path)
  lapply(unique(curve$threshold), function(t) {
    direct <- as.integer(hg_betti(simplicial(seqs, type = "window", window = 3L,
                                              min_count = t)))
    direct <- c(direct, rep(0L, 3L - length(direct)))[1:3]
    at_t <- curve[curve$threshold == t, ]
    expect_identical(at_t$betti[order(at_t$dimension)], direct,
                     label = sprintf("Betti at count %s", t))
  })
  pers <- hg_get(ph)
  expect_true(all(pers$birth >= pers$death))
})

test_that("a clique complex of sequences is the complex of their transition network", {
  seqs <- ring_sequences[1:60]
  net <- Nestimate::build_network(.ho_wide_sequences(seqs), method = "relative")
  expect_identical(simplicial(seqs, threshold = 0.2),
                   simplicial(net, threshold = 0.2))
  expect_identical(simplicial(seqs, threshold = 0.2, direction = "both"),
                   simplicial(net, threshold = 0.2, direction = "both"))
  # long input with the shared sequence arguments gives the same complex
  long <- data.frame(id = rep(seq_along(seqs), lengths(seqs)),
                     step = unlist(lapply(lengths(seqs), seq_len)),
                     code = unlist(seqs))
  expect_identical(
    simplicial(long, threshold = 0.2, actor = "id", action = "code",
               time = "step"),
    simplicial(net, threshold = 0.2))
})

test_that("a Vietoris-Rips complex takes points as well as distances", {
  set.seed(4)
  points <- matrix(stats::rnorm(24), 8, 3,
                   dimnames = list(sprintf("p%d", 1:8), c("x", "y", "z")))
  distances <- as.matrix(stats::dist(points))
  expect_identical(simplicial(points, type = "vr", max_scale = 1.5),
                   simplicial(distances, type = "vr", max_scale = 1.5))
  expect_identical(simplicial(stats::dist(points), type = "vr",
                              max_scale = 1.5),
                   simplicial(distances, type = "vr", max_scale = 1.5))
  frame <- data.frame(id = rownames(points), points)
  expect_identical(simplicial(frame, type = "vr", max_scale = 1.5),
                   simplicial(distances, type = "vr", max_scale = 1.5))
  expect_identical(hg_homology(points, type = "vr", max_dim = 2L),
                   hg_homology(distances, type = "vr", max_dim = 2L))
  expect_error(simplicial(data.frame(a = letters[1:3], b = letters[3:1]),
                          type = "vr"), class = "hypergraphs_bad_input")
})

test_that("hg_get(what = \"betti\") tabulates the Betti numbers", {
  sc <- simplicial(.sw_mat(), threshold = 0.4)
  betti <- hg_get(sc, what = "betti")
  expect_named(betti, c("dimension", "betti"))
  expect_identical(betti$betti, as.integer(hg_betti(sc)))
})

test_that("plot() draws the maximal simplices in order", {
  sc <- simplicial(ring_sequences, type = "window", window = 3L,
                   min_count = 200L)
  facets <- .sc_facets(sc)
  # no drawn simplex is a face of another
  expect_false(any(vapply(seq_along(facets), \(i) {
    any(vapply(facets[-i], \(g) all(facets[[i]] %in% g), logical(1L)))
  }, logical(1L))))
  # the most frequent window set comes first
  counts <- sc$count[match(vapply(facets, paste, character(1L), collapse = ","),
                           vapply(sc$simplices, \(s) paste(sc$nodes[sort(s)],
                                                            collapse = ","),
                                  character(1L)))]
  expect_false(is.unsorted(rev(counts[lengths(facets) == max(lengths(facets))])))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(sc), "ggplot")
  expect_no_error(plot(sc, dismantled = TRUE, top = 3))
  expect_error(plot(sc, top = 0))
})

test_that("plot(type = \"summary\") draws the plot of the simplicial_complex", {
  sc <- simplicial(ring_sequences, type = "window", window = 3L,
                   min_count = 200L)
  plain <- structure(sc, class = setdiff(class(sc), "hypergraphs_simplicial"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    summary_plot <- plot(sc, type = "summary")
    plain_plot <- plot(plain)
    expect_s3_class(summary_plot, "gtable")
    expect_identical(class(summary_plot), class(plain_plot))
    expect_length(summary_plot$grobs, 4L)
    expect_identical(length(summary_plot$grobs), length(plain_plot$grobs))
  } else {
    expect_error(plot(sc, type = "summary"), "gridExtra")
    panels <- plot(sc, type = "summary", combined = FALSE)
    expect_length(panels, 4L)
    expect_identical(names(panels), names(plot(plain, combined = FALSE)))
    expect_true(all(vapply(panels, inherits, logical(1), "ggplot")))
  }
  # simplices stays the default
  expect_s3_class(plot(sc), "ggplot")
  expect_error(plot(sc, type = "summary", top = 3),
               class = "hypergraphs_bad_input")
  expect_error(plot(sc, type = "summary", dismantled = TRUE),
               class = "hypergraphs_bad_input")
  expect_error(plot(sc, type = "faces"))
})

# ---- Audit 2026-11-01: arguments are validated and never ignored ----------

test_that("simplicial() refuses an unknown type with a classed error", {
  m <- .sw_mat()
  expect_error(simplicial(m, type = "foo"), class = "hypergraphs_bad_input")
  expect_error(simplicial(m, type = c("clique", "window")),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(m, direction = "sideways"),
               class = "hypergraphs_bad_input")
})

test_that("simplicial() refuses an argument its type does not read", {
  m <- .sw_mat()
  seqs <- list(c("a", "b", "c", "a", "b"), c("b", "c", "a", "c"))
  h <- hon(seqs, max_order = 2)
  refused <- list(
    list(x = m, validate = TRUE), list(x = m, window = 5L),
    list(x = m, foo = 1), list(x = m, type = "vr", threshold = 0.2),
    list(x = m, type = "vr", verify = FALSE),
    list(x = seqs, type = "window", threshold = 0.2),
    list(x = seqs, type = "window", alpha = 0.01),
    list(x = seqs, type = "window", validate = TRUE,
         null = "hypergeometric", seed = 1L),
    list(x = h, type = "pathway", threshold = 0.2),
    list(x = h, type = "pathway", max_scale = 1))
  invisible(lapply(refused, \(args) {
    expect_error(do.call(simplicial, args), class = "hypergraphs_bad_input")
  }))
  # the arguments each type does read still work
  vr <- simplicial(m, type = "vr", max_scale = 0.6)
  expect_s3_class(vr, "simplicial_complex")
  # pinned for this fixture; a larger scale adds simplices
  expect_identical(vr$n_simplices, 43L)
  expect_gt(simplicial(m, type = "vr", max_scale = 1)$n_simplices, 43L)
  # three points with p-q 0.5, p-r 0.8, q-r 0.94: at 0.6 only p-q joins, so
  # 3 nodes and 1 edge
  points <- matrix(c(0, 0, 0.5, 0, 0, 0.8), 3L, byrow = TRUE,
                   dimnames = list(c("p", "q", "r"), c("x", "y")))
  expect_identical(simplicial(points, type = "vr", max_scale = 0.6)$n_simplices, 4L)
  expect_s3_class(simplicial(h, type = "pathway", max_pathways = 2),
                  "simplicial_complex")
})

test_that("simplicial() refuses missing weights and bad controls, classed", {
  m <- .sw_mat()
  m[1, 2] <- NA
  expect_error(simplicial(m), class = "hypergraphs_bad_input")
  expect_error(simplicial(m, type = "vr"), class = "hypergraphs_bad_input")
  m <- .sw_mat()
  expect_error(simplicial(m, threshold = -1), class = "hypergraphs_bad_input")
  expect_error(simplicial(m, max_dim = -1), class = "hypergraphs_bad_input")
  expect_error(simplicial(m, verify = NA), class = "hypergraphs_bad_input")
  seqs <- list(c("a", "b", "c", "a", "b"), c("b", "c", "a", "c"))
  h <- hon(seqs, max_order = 2)
  expect_error(simplicial(h, type = "pathway", max_pathways = "a"),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(h, type = "pathway", anomaly = "bogus"),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(seqs, type = "pathway"),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(seqs, type = "window", window = 1L),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(seqs, type = "window", validate = NA),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(seqs, type = "window", validate = TRUE,
                          null = "binomial"),
               class = "hypergraphs_bad_input")
  sc <- simplicial(seqs, type = "window")
  expect_error(plot(sc, top = 0), class = "hypergraphs_bad_input")
  expect_error(plot(sc, dismantled = NA), class = "hypergraphs_bad_input")
})

test_that("the measures refuse a non-complex with a classed error", {
  invisible(lapply(list(hg_betti, hg_euler, hg_qanalysis, hg_degree), \(f) {
    expect_error(f(list(a = 1)), class = "hypergraphs_bad_input")
  }))
  expect_error(hg_degree(simplicial(.sw_mat()), normalized = NA),
               class = "hypergraphs_bad_input")
})

test_that("hg_homology() accepts the rips alias and refuses bad input", {
  m <- .sw_mat()
  expect_identical(hg_homology(m, type = "rips", max_dim = 2L),
                   hg_homology(m, type = "vr", max_dim = 2L))
  expect_error(hg_homology(m, type = "foo"), class = "hypergraphs_bad_input")
  expect_error(hg_homology(m, n_steps = 0), class = "hypergraphs_bad_input")
  expect_error(hg_homology(m, max_dim = -1), class = "hypergraphs_bad_input")
  # a clique complex carries no filtration
  expect_error(hg_homology(simplicial(m, threshold = 0.5)),
               class = "hypergraphs_bad_input")
})

test_that("hg_landscape() and hg_bottleneck() refuse bad input, classed", {
  d <- data.frame(dimension = 0L, birth = 0, death = 2)
  expect_error(hg_landscape(1), class = "hypergraphs_bad_input")
  expect_error(hg_landscape(d, k_max = 0), class = "hypergraphs_bad_input")
  expect_error(hg_landscape(d, t_grid = "a"), class = "hypergraphs_bad_input")
  expect_error(hg_bottleneck(1, d), class = "hypergraphs_bad_input")
  expect_error(hg_bottleneck(d, data.frame(a = 1)),
               class = "hypergraphs_bad_input")
  expect_error(hg_bottleneck(d, d, dimension = "a"),
               class = "hypergraphs_bad_input")
  expect_error(hg_bottleneck(d, d, tol = -1), class = "hypergraphs_bad_input")
})

# ---- simplicial closure of a hypergraph ----

closure_membership <- data.frame(
  node = c("a", "b", "c", "a", "b", "c", "c", "d", "e", "f"),
  hyperedge = c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4)
)

test_that("simplicial() of a hypergraph is the closure of its hyperedges", {
  skip_on_cran()
  hg <- hypergraph(closure_membership, node = "node", hyperedge = "hyperedge")
  sc <- simplicial(hg)
  expect_s3_class(sc, "simplicial_complex")
  expect_identical(sc$type, "hypergraph")
  # oracle: every non-empty subset of every hyperedge, written out by hand
  by_hand <- c("a", "b", "c", "d", "e", "f", "a,b", "a,c", "b,c", "c,d",
               "e,f", "a,b,c")
  ours <- vapply(sc$simplices, \(s) paste(sort(sc$nodes[s]), collapse = ","),
                 character(1L))
  expect_setequal(ours, by_hand)
  expect_identical(as.integer(sc$f_vector), c(6L, 5L, 1L))
  # two components ({a, b, c, d} and {e, f}) and no hole
  expect_identical(as.integer(hg_betti(sc)), c(2L, 0L, 0L))
  # a face's count is the largest count of a hyperedge holding it
  count_of <- stats::setNames(sc$count, ours)
  expect_identical(unname(count_of[c("a,b,c", "a,b", "c,d", "e,f")]),
                   c(2, 2, 1, 1))
})

test_that("min_count keeps the sets held by that many hyperedges", {
  skip_on_cran()
  hg <- hypergraph(closure_membership, node = "node", hyperedge = "hyperedge")
  sc <- simplicial(hg, min_count = 2)
  ours <- vapply(sc$simplices, \(s) paste(sort(sc$nodes[s]), collapse = ","),
                 character(1L))
  # every node stays a vertex; only {a, b, c} and its faces are simplices
  expect_setequal(ours, c("a", "b", "c", "d", "e", "f", "a,b", "a,c", "b,c",
                          "a,b,c"))
  expect_error(simplicial(hg, min_count = 3), class = "hypergraphs_bad_input")
})

test_that("the closure does not depend on the order of the hyperedges", {
  skip_on_cran()
  hg <- hypergraph(closure_membership, node = "node", hyperedge = "hyperedge")
  shuffled <- hypergraph(closure_membership[c(9, 10, 7, 8, 4:6, 1:3), ],
                         node = "node", hyperedge = "hyperedge")
  key <- \(sc) sort(vapply(sc$simplices,
                           \(s) paste(sort(sc$nodes[s]), collapse = ","),
                           character(1L)))
  expect_identical(key(simplicial(shuffled)), key(simplicial(hg)))
})

test_that("the closure lies inside the clique complex of the pairwise network", {
  skip_on_cran()
  # {a, b}, {b, c}, {a, c} make a triangle of pairs that no hyperedge holds
  hg <- hypergraph(data.frame(node = c("a", "b", "b", "c", "a", "c"),
                              hyperedge = c(1, 1, 2, 2, 3, 3)),
                   node = "node", hyperedge = "hyperedge")
  closure <- simplicial(hg)
  cliques <- simplicial(pairwise_network(hg))
  key <- \(sc) vapply(sc$simplices,
                      \(s) paste(sort(sc$nodes[s]), collapse = ","),
                      character(1L))
  expect_true(all(key(closure) %in% key(cliques)))
  expect_false("a,b,c" %in% key(closure))
  expect_true("a,b,c" %in% key(cliques))
  # the closure keeps the hole the clique complex fills
  expect_identical(as.integer(hg_betti(closure))[2L], 1L)
})

test_that("hg_homology() reads the count filtration of a hypergraph closure", {
  skip_on_cran()
  hg <- hypergraph(closure_membership, node = "node", hyperedge = "hyperedge")
  ph <- hg_homology(simplicial(hg))
  expect_s3_class(ph, "persistent_homology")
  persistence <- hg_get(ph)
  # two components remain at count 1: one essential class and the one born
  # at count 1 never dies either
  expect_identical(sum(persistence$death == 0), 2L)
})

test_that("simplicial(type = \"hypergraph\") refuses other input and arguments", {
  skip_on_cran()
  hg <- hypergraph(closure_membership, node = "node", hyperedge = "hyperedge")
  expect_error(simplicial(hg, threshold = 1), class = "hypergraphs_bad_input")
  expect_error(simplicial(diag(3), type = "hypergraph"),
               class = "hypergraphs_bad_input")
  expect_output(print(simplicial(hg)), "Simplicial closure of a hypergraph")
})
