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
  skip_on_cran()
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
  skip_on_cran()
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
  skip_on_cran()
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
  skip_on_cran()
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

# ---- CRAN review of 2026-12-27: exact shortcuts and printed output --------

test_that("member lists are sorted and distinct for dense and sparse storage", {
  dense <- matrix(c(0, 2, 1, 0,
                    1, 0, 0, 0,
                    3, 1, 0, 0), nrow = 3, byrow = TRUE,
                  dimnames = list(c("a", "b", "c"), paste0("e", 1:4)))
  by_hand <- list(c(2L, 3L), c(1L, 3L), 1L, integer(0))
  expect_identical(.thg_edge_members(dense), by_hand)
  sparse <- Matrix::Matrix(dense, sparse = TRUE)
  expect_identical(.thg_edge_members(sparse), by_hand)
  # a triplet matrix may hold one cell twice and in any order
  triplet <- methods::as(sparse, "TsparseMatrix")
  triplet@i <- rev(c(triplet@i, triplet@i[1L]))
  triplet@j <- rev(c(triplet@j, triplet@j[1L]))
  triplet@x <- rev(c(triplet@x, triplet@x[1L]))
  expect_identical(.thg_edge_members(triplet), by_hand)
  expect_identical(.thg_edge_members(dense[, 0L, drop = FALSE]), list())
})

test_that("default hyperedge weights equal the dispersion of each column", {
  gamma <- matrix(c(1, 1, 0, 2.5,
                    1, 0, 0, 0.5,
                    1, 3, 0, 1,
                    0, 1, 0, 1), nrow = 4, byrow = TRUE)
  by_column <- vapply(seq_len(ncol(gamma)), function(j) {
    x <- gamma[gamma[, j] > 0, j]
    if (length(x)) .hl_pop_sd(x) + 1 else 1
  }, numeric(1L))
  expect_identical(.hl_default_edge_weights(gamma), by_column)
  # all members weigh 1, or the hyperedge is empty: exactly 1
  expect_identical(.hl_default_edge_weights(gamma)[c(1L, 3L)], c(1, 1))
  expect_identical(.hl_default_edge_weights((gamma > 0) * 1L), rep(1, 4L))
})

test_that("scaling the columns equals the product with a diagonal matrix", {
  set.seed(7)
  x <- matrix(round(runif(15), 3), nrow = 3,
              dimnames = list(c("a", "b", "c"), paste0("e", 1:5)))
  coef <- c(0.5, 0, 1 / 3, 2, 1)
  expect_identical(.thg_scale_cols(x, coef),
                   x %*% diag(x = coef, nrow = length(coef)))
  one <- x[, 1L, drop = FALSE]
  expect_identical(.thg_scale_cols(one, 3), one %*% diag(x = 3, nrow = 1L))
  storage.mode(x) <- "integer"
  expect_identical(.thg_scale_cols(x, coef),
                   x %*% diag(x = coef, nrow = length(coef)))
})

test_that("wide sequences read the same from character and factor columns", {
  wide <- data.frame(t1 = c("a", "b", NA, "c"), t2 = c("b", NA, NA, "a"),
                     t3 = c(NA, "c", NA, "b"), t4 = c("d", NA, NA, NA),
                     stringsAsFactors = FALSE)
  # trailing missing values are cut, a missing value inside is kept
  expect_identical(
    unname(.wh_parse_input(wide, action = NULL, actor = NULL, time = NULL)),
    list(c("a", "b", NA, "d"), c("b", NA, "c"), character(0),
         c("c", "a", "b"))
  )
  as_factors <- wide
  as_factors[] <- lapply(wide, factor, levels = c("a", "b", "c", "d"))
  expect_identical(hypergraph_window(wide, window = 2L),
                   hypergraph_window(as_factors, window = 2L))
})

test_that("a zero eigenvalue and an equal difference are exactly 0", {
  skip_on_cran()
  hg <- hypergraph_membership(
    data.frame(node = c("a", "b", "c", "b", "c", "d", "d", "e"),
               hyperedge = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3")),
    node = "node", hyperedge = "hyperedge"
  )
  spectrum <- hg_cluster(hg, k = 2, seed = 1, what = "eigenvalues")
  expect_identical(spectrum$value[1L], 0)
  expect_true(all(spectrum$value[-1L] > 1e-8))
  expect_identical(.hl_zap_spectrum(c(-5.8e-17, 3e-17, 0.07, 1), 4L),
                   c(0, 0, 0.07, 1))

  moves <- data.frame(
    message = rep(paste0("m", 1:16), each = 2),
    code = rep(c("plan", "ask", "plan", "check", "ask", "check", "plan",
                 "ask"), 4),
    level = rep(c("high", "high", "low", "low"), 8)
  )
  messages <- hypergraph(moves, node = "code", hyperedge = "message")
  table <- hg_get(hg_compare(messages, group = "level", n_perm = 19,
                             n_boot = 19, seed = 1))
  equal <- table$higher == "equal"
  expect_true(any(equal))
  expect_identical(table$diff[equal], rep(0, sum(equal)))
  expect_false(any(abs(c(table$lower, table$upper)) > 0 &
                     abs(c(table$lower, table$upper)) < 1e-12))
})

test_that("printed headers count in the singular and tables stay readable", {
  one <- hypergraph(list(c("a", "b", "c")), window = 3)
  header <- capture.output(print(one))[1:2]
  expect_match(header[1L], "3 nodes, 1 hyperedge \\(", perl = TRUE)
  expect_match(header[2L], "1 window from 1 sequence\\)$")

  skip_on_cran()
  hg <- text_hypergraph(c(
    cooking_1 = "simmer the soup with onions and carrots and salt",
    cooking_2 = "this soup recipe needs onions, carrots and salt",
    cooking_3 = "carrots and onions make a sweet soup",
    space_1 = "the telescope revealed a distant galaxy and stars",
    space_2 = "astronomers aimed the telescope at the stars",
    space_3 = "a distant galaxy full of stars",
    both = "astronomers eat soup with carrots under the stars"
  ), stop_words = c("the", "with", "and", "a", "this", "at", "of", "under"))
  fit <- hg_mmsbm(hg, k = 2, seed = 1)
  shown <- capture.output(print(fit))
  expect_false(any(grepl("[0-9]e[-+][0-9]", shown)))
  # the table keeps the fitted values
  expect_true(any(hg_get(fit)$membership < 1e-20))
})

test_that("a distribution with one value plots without a message", {
  hg <- hypergraph_membership(
    data.frame(node = c("a", "b", "c", "a", "c", "d"),
               hyperedge = c(1, 1, 1, 2, 2, 2)),
    node = "node", hyperedge = "hyperedge"
  )
  sizes <- hg_edges(hg, what = "distribution")
  expect_identical(nrow(sizes), 1L)
  expect_no_message(ggplot2::ggplot_build(plot(sizes)))
})

test_that("print methods break a header wider than the console", {
  skip_on_cran()
  written <- function(text, width) {
    old <- options(width = width)
    on.exit(options(old))
    utils::capture.output(.ho_cat(text))
  }
  header <- paste("Higher-order network: 12 states, 36 nodes, 189 rules",
                  "(highest order 2, min_freq 1, 200 sequences)\n")
  expect_identical(written(header, 200), sub("\n$", "", header))
  expect_identical(
    written(header, 80),
    c("Higher-order network: 12 states, 36 nodes, 189 rules",
      "  (highest order 2, min_freq 1, 200 sequences)"))
  # no parenthesis to break at: the line is filled, and an indented line
  # keeps its indent and adds two columns to the continuation
  sizes <- paste0("  Cluster sizes: ",
                  paste(sprintf("Cluster %d = %d", 1:9, 3:11), collapse = ", "),
                  "\n")
  broken <- written(sizes, 60)
  expect_true(all(nchar(broken) <= 60))
  expect_identical(substr(broken, 1, 4), c("  Cl", rep("    ", 2)))
  expect_identical(gsub(" +", " ", paste(trimws(broken), collapse = " ")),
                   trimws(sizes))
  # a line within the width, a missing final newline and empty lines are
  # written as cat() writes them
  texts <- list("a\n", "a", "", "\n", "a\n\nb\n", c("x", "y\n"))
  same <- vapply(texts, function(text) {
    identical(utils::capture.output(.ho_cat(text, sep = "")),
              utils::capture.output(cat(text, sep = "")))
  }, logical(1))
  expect_true(all(same))
  # every header of the fitted examples fits an 80-column console
  old <- options(width = 80)
  on.exit(options(old))
  printed <- c(
    utils::capture.output(print(hon(ring_sequences, max_order = 2L))),
    utils::capture.output(print(hypergraph(tutoring_events, action = "event",
                                           session = "trial",
                                           time = "position", window = 3))))
  expect_true(all(nchar(printed) <= 80))
})

test_that("a seed defaults to NULL, and NULL draws it from the session", {
  # the layout seed of plot() is the one fixed default: a figure that moves
  # between two calls is no use, and the stream is restored on exit
  skip_on_cran()
  ns <- asNamespace("hypergraphs")
  visible <- grep("^[.]", ls(ns), invert = TRUE, value = TRUE)
  fns <- Filter(is.function, mget(visible, envir = ns))
  seeded <- Filter(function(f) "seed" %in% names(formals(f)), fns)
  fixed <- !vapply(seeded, function(f) is.null(formals(f)$seed), logical(1))
  expect_identical(names(seeded)[fixed], "plot.net_hg")

  corpus <- c(a = "salt soup onions salt night", b = "soup salt pepper night",
              c = "stars sky night moon", d = "moon sky stars comet",
              e = "onions pepper soup stock", f = "comet moon sky night")
  hg <- text_hypergraph(corpus)
  labels <- c(a = "food", b = "food", c = "sky", d = "sky", e = "food",
              f = "sky")
  ring_hon <- hon(ring_sequences, max_order = 2L)
  calls <- list(
    hg_topics = function(seed = NULL) {
      hg_topics(hg, k = 2, nstart = 3, seed = seed)
    },
    hg_topic_search = function(seed = NULL) {
      suppressWarnings(hg_topic_search(hg, k = 2:3, nstart = 2, n = 4,
                                       seed = seed))
    },
    hg_stability = function(seed = NULL) {
      suppressWarnings(hg_stability(hg, k = 2, n_boot = 5, fraction = 0.7,
                                    seed = seed))
    },
    hg_communities = function(seed = NULL) {
      hg_communities(ring_hon, trials = 2L, seed = seed)
    },
    hg_classify = function(seed = NULL) {
      hg_classify(hg, labels = labels, holdout = 0.34, seed = seed)
    })
  old <- if (exists(".Random.seed", globalenv())) {
    get(".Random.seed", globalenv())
  }
  on.exit(if (is.null(old)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old, envir = globalenv())
  })
  checked <- vapply(calls, function(run) {
    set.seed(3)
    first <- run()
    after_null <- get(".Random.seed", globalenv())
    # the seed NULL stands for: one draw from the stream that set.seed(3) starts
    set.seed(3)
    drawn <- sample.int(.Machine$integer.max %/% 2L, 1L)
    after_draw <- get(".Random.seed", globalenv())
    seeded <- run(seed = drawn)
    after_seeded <- get(".Random.seed", globalenv())
    c(same_as_drawn_seed = identical(first, seeded),
      moves_one_draw = identical(after_null, after_draw),
      seeded_keeps_stream = identical(after_seeded, after_draw))
  }, logical(3))
  expect_true(all(checked))
  # the seed that was drawn is kept with the fit and printed
  set.seed(3)
  drawn <- sample.int(.Machine$integer.max %/% 2L, 1L)
  set.seed(3)
  fit <- calls$hg_communities()
  expect_match(utils::capture.output(print(fit))[[7]],
               sprintf("seed %d\\)$", drawn))
  # an argument that is no whole number is refused by all five
  refused <- vapply(calls, function(run) {
    inherits(tryCatch(run(seed = 1.5), error = identity),
             "hypergraphs_bad_input")
  }, logical(1))
  expect_true(all(refused))
})
