# Regressions from the function-by-function audit of 2026-12-26. Each test
# holds the reproducer of one defect with the value derived by hand.

test_that("the swap null mixes on a sparse hypergraph and keeps the margins", {
  skip_on_cran()
  # 40 nodes in 20 disjoint pairs, each pair in 3 hyperedges of its own:
  # fill 0.05, and every hyperedge is repeated 3 times
  d <- data.frame(node = rep(sprintf("n%02d", 1:40), each = 3),
                  hyperedge = sprintf("e%02d",
                                      rep((rep(1:20, each = 2) - 1L) * 3L,
                                          each = 3) + 1:3))
  hg <- hypergraph_membership(d, node = "node", hyperedge = "hyperedge")
  m <- (hg$incidence > 0) * 1L
  set.seed(1)
  moved <- .thg_swap_chain(m, attempts = 10L * sum(m))
  expect_identical(rowSums(moved), rowSums(m))
  expect_identical(colSums(moved), colSums(m))
  # the burn-in alone moves most memberships; two random rows and columns
  # moved almost none at this fill
  expect_gt(mean(moved[m == 1L] == 0L), 0.5)
  test <- hg_null_test(hg, "repeated_edges", n = 99, seed = 1)
  expect_lt(test$null_mean, test$observed / 4)
  expect_equal(test$p_value, 0.01)
})

test_that("the swap chain is uniform over the matrices with the margins", {
  skip_on_cran()
  m0 <- matrix(c(1L, 1L, 0L, 0L,
                 0L, 1L, 0L, 0L,
                 0L, 0L, 1L, 1L,
                 0L, 0L, 1L, 0L), 4, byrow = TRUE)
  grid <- as.matrix(expand.grid(rep(list(0:1), 16)))
  feasible <- apply(grid, 1L, \(v) {
    x <- matrix(v, 4)
    all(rowSums(x) == rowSums(m0)) && all(colSums(x) == colSums(m0))
  })
  set.seed(1)
  state <- m0
  seen <- vapply(seq_len(4000L), \(i) {
    state <<- .thg_swap_chain(state, 30L)
    paste(state, collapse = "")
  }, character(1L))
  expect_identical(length(unique(seen)), sum(feasible))
  expect_gt(stats::chisq.test(table(seen))$p.value, 0.001)
  # a matrix more than half full is swapped on its complement
  set.seed(2)
  dense <- .thg_swap_chain(1L - m0, 200L)
  expect_identical(rowSums(dense), rowSums(1L - m0))
  expect_identical(colSums(dense), colSums(1L - m0))
})

test_that("a counted set's share counts hyperedges emptied by threshold", {
  shares <- data.frame(
    doc = rep(c("d1", "d2", "d3", "d4"), each = 3),
    topic = rep(c("T1", "T2", "T3"), 4),
    s = c(.6, .3, .1, .6, .3, .1, .34, .33, .33, .9, .05, .05))
  sets <- hg_get(hypergraph_membership(shares, node = "topic",
                                       hyperedge = "doc", weight = "s",
                                       threshold = .5, top = Inf),
                 what = "sets")
  # T1 is present in 3 of the 4 documents; d3 has no topic at .5
  expect_identical(sets$count, 3L)
  expect_equal(sets$share, 0.75)
})

test_that("a fractional time grid finds the events recorded on it", {
  d <- do.call(rbind, lapply(0:20, \(k) {
    data.frame(n = c("a", "b"), e = paste0("m", k), t = k / 10)
  }))
  x <- hypergraph_temporal(d, node = "n", hyperedge = "e", time = "t")
  expect_true(all(hg_growth(x, step = .1)$n_edges == 1L))
  expect_true(all(hg_growth(x, step = .1, window = 0)$n_edges == 1L))
})

test_that("zero-weight and repeated temporal memberships agree with the static hypergraph", {
  d <- data.frame(n = c("a", "b", "c", "d"), e = c("x", "x", "y", "y"),
                  t = 1, w = c(1, 1, 0, 0))
  z <- hypergraph_temporal(d, node = "n", hyperedge = "e", time = "t",
                           weight = "w")
  expect_identical(hg_growth(z)$n_edges, 1L)
  expect_identical(hg_growth(z)$n_nodes, 2L)
  expect_identical(hg_snapshot(z, at = 1)$nodes, c("a", "b"))
  twice <- hypergraph_temporal(data.frame(n = c("a", "a", "b"), e = "x", t = 1),
                               node = "n", hyperedge = "e", time = "t")
  expect_equal(max(hg_snapshot(twice, at = 1)$incidence), 1)
})

test_that("a snapshot without hyperedges keeps its tables and refuses a projection", {
  x <- hypergraph_temporal(
    data.frame(n = c("a", "b", "c", "b"), e = c("e1", "e1", "e2", "e2"),
               t = c(1, 1, 5, 5)),
    node = "n", hyperedge = "e", time = "t")
  empty <- hg_snapshot(x, at = 3)
  expect_named(hg_measures(empty, "edges"), c("edge", "size"))
  expect_named(hg_measures(empty, "overlap"),
               c("edge_1", "edge_2", "overlap", "overlap_coefficient",
                 "jaccard"))
  expect_error(pairwise_network(empty), class = "hypergraphs_empty_result")
})

test_that("a logical adjacency matrix is a network, not sequences", {
  k3 <- matrix(1, 3, 3) - diag(3)
  dimnames(k3) <- list(letters[1:3], letters[1:3])
  expect_identical(hg_get(simplicial(k3 > 0), "f_vector")$count,
                   hg_get(simplicial(k3), "f_vector")$count)
})

test_that("missing distances and coordinates are refused", {
  d <- as.matrix(dist(c(0, 1, 3)))
  d[1, 2] <- d[2, 1] <- NA
  expect_error(hg_homology(d, type = "vr", max_dim = 0),
               class = "hypergraphs_bad_input")
  expect_error(simplicial(data.frame(x = c(0, 1, NA), y = c(0, 0, 1)),
                          type = "vr"),
               class = "hypergraphs_bad_input")
})

test_that("a window complex cut by max_dim says so", {
  cut <- simplicial(list(c("a", "b", "c")), type = "window", max_dim = 1)
  expect_true(cut$truncated)
  expect_warning(hg_betti(cut))
  whole <- simplicial(list(c("a", "b", "c")), type = "window")
  expect_false(whole$truncated)
  expect_identical(unname(hg_betti(whole)[1:2]), c(1L, 0L))
})

test_that("the bottleneck distance does not depend on the scale of the weights", {
  set.seed(1)
  draw <- function() {
    m <- matrix(runif(36), 6)
    m <- (m + t(m)) / 2
    diag(m) <- 0
    m
  }
  w <- draw()
  v <- draw()
  at <- function(k) {
    hg_bottleneck(hg_homology(w * k, max_dim = 1),
                  hg_homology(v * k, max_dim = 1)) / k
  }
  expect_equal(at(1e-7), at(1), tolerance = 1e-6)
  expect_equal(at(1e5), at(1), tolerance = 1e-6)
  # hand value: one bar (0, 2) against (0, 3)
  expect_equal(unname(hg_bottleneck(
    data.frame(dimension = 0L, birth = 0, death = 2e-8),
    data.frame(dimension = 0L, birth = 0, death = 3e-8))), 1e-8)
})

test_that("a diagram with non-numeric values is refused by the landscape", {
  expect_error(
    hg_landscape(data.frame(dimension = 0L, birth = "0", death = "2"),
                 dimension = 0),
    class = "hypergraphs_bad_input")
})

test_that("one-direction HYPA tables are sorted by the adjusted tail", {
  set.seed(3)
  x <- lapply(1:60, \(i) sample(letters[1:4], 15, TRUE,
                               prob = c(.5, .3, .15, .05)))
  over <- hg_get(hypa(x, order = 1:3, min_count = 1,
                      p_adjust = "bonferroni"), type = "over")
  expect_false(is.unsorted(over$p_adj))
})

test_that("a bootstrap of six orders plots, and honem takes an unnamed matrix", {
  skip_on_cran()
  s <- c(rep(list(c("x", "a", "a2", "a3", "a4", "a5", "b")), 80),
         rep(list(c("y", "a", "a2", "a3", "a4", "a5", "c")), 80))
  p <- plot(hg_bootstrap(s, n_boot = 5, max_order = 6, seed = 1))
  expect_no_error(ggplot2::ggplot_build(p))
  emb <- honem(matrix(c(0, 1, 0, 0, 0, 1, 1, 0, 0), 3, byrow = TRUE), dim = 2)
  expect_identical(hg_get(emb)$node, c("1", "2", "3"))
  expect_error(honem(matrix(c(0, -1, 1, 0), 2)),
               class = "hypergraphs_bad_input")
})

test_that("AMI of two all-singleton labelings is 1", {
  values <- vapply(c(14L, 18L, 19L, 22L, 309L), \(n) {
    p <- data.frame(node = sprintf("n%03d", seq_len(n)), label = seq_len(n))
    hg_agreement(p, p, method = "ami")$ami
  }, numeric(1L))
  expect_equal(values, rep(1, 5))
})

test_that("Hy-MMSBM memberships and affinities are never negative", {
  skip_on_cran()
  e <- list(c(1, 2, 3), c(1, 2), c(2, 3), c(1, 3, 4), c(4, 5, 6), c(5, 6),
            c(4, 6), c(5, 6, 7), c(4, 5, 6, 7), c(7, 1), 3)
  h <- hypergraph_membership(
    data.frame(node = paste0("n", unlist(e)),
               hyperedge = sprintf("e%02d", rep(seq_along(e), lengths(e)))),
    node = "node", hyperedge = "hyperedge")
  fit <- suppressWarnings(hg_mmsbm(h, k = 5, seed = 4, w_prior = 0,
                                   nstart = 5))
  expect_gte(min(hg_get(fit)$membership), 0)
  expect_gte(min(hg_get(fit, what = "affinity")$affinity), 0)
})

test_that("co-clustering a disconnected hypergraph warns that it is unidentified", {
  d <- data.frame(node = c("a", "b", "a", "b", "c", "d", "c", "d"),
                  hyperedge = c("x", "x", "y", "y", "z", "z", "w", "w"))
  hg <- hypergraph_membership(d, node = "node", hyperedge = "hyperedge")
  expect_warning(hg_cocluster(hg, k = 2, seed = 1),
                 class = "hypergraphs_tied_spectrum")
})

test_that("text: comparisons survive tag stripping and entities decode once", {
  out <- clean_text(paste("Anxiety fell in the peer group (p < 0.05).",
                          "Teachers <b>reported</b> heavier workloads.",
                          "Attendance rose (n > 40)."))
  expect_match(out, "Teachers reported heavier workloads", fixed = TRUE)
  expect_match(out, "Attendance rose", fixed = TRUE)
  expect_match(clean_text("a &amp;lt; b plain words here"), "&lt;",
               fixed = TRUE)
})

test_that("text: window hyperedges weigh by their number of windows", {
  docs <- c(a = "one two three four", b = "one two three five",
            c = "one two three six", d = "four five six one")
  text <- text_hypergraph(docs, construction = "window", window = 3)
  plain <- hypergraph_window(lapply(docs, \(s) strsplit(s, " ")[[1]]),
                             window = 3)
  # "one+three+two" is the window of three documents
  expect_identical(text$window_counts, plain$window_counts)
  expect_equal(hg_pagerank(text)$pagerank, hg_pagerank(plain)$pagerank)
})

test_that("text: marks, apostrophes and empty ids", {
  hg <- text_hypergraph(c(a = "re\u0301sume\u0301 don\u2019t stop",
                          b = "re\u0301sume\u0301 stop"),
                        stop_words = "don\u2019t")
  words <- hg_get(hg, what = "vocabulary")$word
  expect_true("re\u0301sume\u0301" %in% words)
  expect_false(any(c("re", "sume", "don't") %in% words))
  expect_error(
    text_hypergraph(data.frame(id = c("", "b"), t = c("soup salt", "soup")),
                    column = "t", id = "id"),
    class = "hypergraphs_bad_input")
})

test_that("text: a top word outside the clustered documents has no exclusivity", {
  h <- text_hypergraph(c(a = "soup salt", b = "soup onion", c = "moon sky"))
  w <- data.frame(topic = "A", word = c("soup", "moon"))
  expect_warning(
    q <- hg_topic_quality(h, c(a = "A", b = "A"), words = w,
                          exclusivity = "share"),
    class = "hypergraphs_undefined_statistic")
  expect_true(is.na(q$exclusivity))
})

test_that("hg_topics() factorizes a dense hypergraph before Matrix is attached", {
  hg <- hypergraph_membership(
    data.frame(node = c("a", "a", "b", "b", "c", "c", "d", "d", "a"),
               hyperedge = c("x", "y", "x", "y", "z", "w", "z", "w", "z")),
    node = "node", hyperedge = "hyperedge")
  inc <- .tm_counts(hg)
  expect_s4_class(inc, "dgCMatrix")
  expect_equal(unname(as.matrix(inc)), unname(hg$incidence + 0))
})

test_that("the holdout split does not depend on the locale's collation", {
  labels <- stats::setNames(rep(c("apple", "Banana"), each = 10),
                            sprintf("v%02d", 1:20))
  split_in <- function(locale) {
    old <- Sys.getlocale("LC_COLLATE")
    on.exit(Sys.setlocale("LC_COLLATE", old), add = TRUE)
    if (identical(suppressWarnings(Sys.setlocale("LC_COLLATE", locale)), "")) {
      return(NULL)
    }
    names(.thg_holdout_split(labels, holdout = .4, seed = 1)$hidden)
  }
  c_split <- split_in("C")
  other <- split_in("en_US.UTF-8")
  skip_if(is.null(other), "en_US.UTF-8 collation not available")
  expect_identical(other, c_split)
})

test_that("hon() extracts the Xu et al. (2016) rules by default", {
  skip_on_cran()
  seqs <- list(c("a", "b", "c"), c("a", "b", "c"), c("d", "b", "e"),
               c("d", "b", "e"), c("a", "b", "c", "a", "b", "c"))
  expect_identical(formals(hon)$method, "hon")
  expect_identical(hg_get(hon(seqs, max_order = 2)),
                   hg_get(hon(seqs, max_order = 2, method = "hon")))
  # the listing order of the sequences does not change the default result
  expect_identical(hg_get(hon(seqs, max_order = 2)),
                   hg_get(hon(rev(seqs), max_order = 2)))
})

test_that("directed Infomap returns a partition that shortens the reported codelength", {
  skip_on_cran()
  skip_if_not_installed("igraph")
  links <- rbind(
    c("e01", "a"), c("e01", "b"), c("e01", "d"), c("e02", "b"), c("e02", "c"),
    c("e02", "d"), c("e03", "f"), c("e03", "g"), c("e03", "h"), c("e04", "g"),
    c("e04", "h"), c("e05", "f"), c("e05", "h"), c("e06", "a")
  )
  membership <- data.frame(hyperedge = links[, 1L], node = links[, 2L])
  sources <- c(e01 = "c", e02 = "a", e03 = "e", e04 = "f", e05 = "g",
               e06 = "e")
  hg <- hypergraph_membership(membership, node = "node",
                              hyperedge = "hyperedge")
  fit <- hg_communities(hg, n_runs = 4, trials = 5, method = "citation",
                        edge_source = sources, directed = TRUE)
  runs <- hg_get(fit, what = "runs")
  parts <- hg_get(fit, what = "partitions")
  projection <- fit$projection
  # the reported codelength is the codelength of the reported partition
  recomputed <- vapply(runs$run, function(r) {
    part <- parts[parts$run == r, ]
    .hg_map_codelength(projection,
                       part$community[match(rownames(projection), part$node)],
                       directed = TRUE)
  }, numeric(1L))
  expect_equal(runs$codelength, recomputed, tolerance = 1e-12)
  # one community for all nodes codes at 2.718 bits; the two planted groups
  # code at 1.946 bits, and no run may be longer than that
  planted <- ifelse(rownames(projection) %in% c("a", "b", "c", "d"), 1, 2)
  expect_true(all(runs$codelength <=
                    .hg_map_codelength(projection, planted, TRUE) + 1e-10))
  again <- hg_communities(hg, n_runs = 4, trials = 5, method = "citation",
                          edge_source = sources, directed = TRUE)
  expect_identical(hg_get(again, what = "partitions"), parts)
})

test_that("an empty list of sequences is refused with a classed error", {
  expect_error(hypergraph(list()), class = "hypergraphs_bad_input")
  expect_error(hypergraph_window(list()), class = "hypergraphs_bad_input")
})
