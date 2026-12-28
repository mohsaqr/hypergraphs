# Regressions from the outside review of 0.8.1 (2026-12-27). Each test holds
# the input that showed one defect, with the value derived by hand.

.rev_corpus <- function() {
  text_hypergraph(c(a = "salt soup night", b = "soup salt night",
                    c = "moon stars night", d = "stars moon night"))
}

# ---- hg_compare(): a tolerance at the precision of each measure ----------

test_that("a small difference between two groups is reported, not set to 0", {
  # nodes a and b share every hyperedge; in group Y the weight of b is
  # 1 + 4e-8, which moves the PageRank of a by 0.85 * (1/2 - 1/2.00000004)
  skip_on_cran()
  d <- data.frame(v = rep(c("a", "b"), 20), e = rep(1:20, each = 2),
                  g = rep(c("X", "Y"), each = 20),
                  w = c(rep(1, 20), rep(c(1, 1 + 4e-8), 10)))
  hg <- hypergraph_membership(d, node = "v", hyperedge = "e", weight = "w")
  tab <- hg_get(hg_compare(hg, group = "g", type = "pagerank", n_perm = 99,
                           n_boot = 99, seed = 1))
  shift <- 0.85 * (1 / 2 - 1 / 2.00000004)
  expect_equal(tab$diff, c(shift, -shift), tolerance = 1e-6)
  expect_identical(tab$higher, c("X", "Y"))
  expect_true(all(tab$lower != 0 & tab$upper != 0))
  expect_lt(tab$p_value[[1]], 1)
})

test_that("degree shares of 1/10000 and 1/10001 are not called equal", {
  skip_on_cran()
  n <- c(X = 10000L, Y = 10001L)
  d <- do.call(rbind, lapply(names(n), \(g) {
    data.frame(v = c("a", rep("b", n[[g]] - 1L)),
               e = paste0(g, seq_len(n[[g]])), g = g)
  }))
  hg <- hypergraph_membership(d, node = "v", hyperedge = "e")
  tab <- hg_get(hg_compare(hg, group = "g", type = "degree", n_perm = 9,
                           n_boot = 9, seed = 1))
  expect_equal(tab$diff[[1]], 1 / 10000 - 1 / 10001, tolerance = 1e-9)
  expect_identical(tab$higher, c("X", "Y"))
})

test_that("the tolerance of a comparison follows the measure and its size", {
  # rounding only for degree and clique, and it shrinks with the scores
  expect_lt(.hg_cmp_precision("degree", 1e-4, 2L, 0.85), 1e-15)
  expect_lt(.hg_cmp_precision("clique", 1, 100L, 0.85), 1e-11)
  # PageRank adds what its iteration leaves in each of the two scores
  left <- 2 * .hg_cmp_pagerank_tol * 0.85 / 0.15
  expect_equal(.hg_cmp_precision("pagerank", 1e-4, 2L, 0.85), left)
  expect_lt(left, 1e-10)
  # two groups with the same hyperedges still differ by exactly 0
  d <- data.frame(v = rep(c("a", "b", "c"), 4),
                  e = rep(paste0("e", 1:4), each = 3),
                  g = rep(c("X", "Y", "X", "Y"), each = 3))
  hg <- hypergraph_membership(d, node = "v", hyperedge = "e")
  # a bootstrap draw that holds one group only is left out with a warning
  tab <- hg_get(suppressWarnings(
    hg_compare(hg, group = "g", n_perm = 9, n_boot = 9, seed = 1),
    classes = "hypergraphs_undefined_statistic"))
  expect_identical(tab$diff, numeric(nrow(tab)))
  expect_identical(unique(tab$higher), "equal")
  expect_identical(tab$p_value, rep(1, nrow(tab)))
})

# ---- hg_classify(holdout = ): labels are checked before the split --------

test_that("a label for no node is refused whichever labels are held out", {
  hg <- .rev_corpus()
  labels <- c(a = "A", b = "A", ghost = "A", c = "B", d = "B")
  refused <- vapply(1:20, \(seed) {
    inherits(tryCatch(hg_classify(hg, labels, holdout = 0.5, seed = seed),
                      error = identity), "hypergraphs_bad_input")
  }, logical(1))
  expect_true(all(refused))
})

test_that("a label for a dropped document takes no part in the split", {
  # f holds stop words only and is dropped when the hypergraph is built
  part <- suppressWarnings(
    text_hypergraph(c(a = "salt soup night", b = "soup salt night",
                      c = "moon stars night", d = "stars moon night",
                      e = "salt bread night", f = "of the"),
                    stop_words = c("of", "the")),
    classes = "hypergraphs_dropped_documents")
  expect_false("f" %in% part$nodes)
  labels <- c(a = "A", b = "A", e = "A", c = "B", d = "B", f = "B")
  expect_warning(
    fit <- hg_classify(part, labels, holdout = 0.5, seed = 1),
    class = "hypergraphs_dropped_documents")
  expect_false("f" %in% fit$node)
  # A has three labels (round(1.5) = 2 held out), B the two that are left
  # (one held out): f is neither trained on nor tested
  expect_identical(sum(fit$split == "test"), 3L)
  expect_identical(sum(fit$split == "train"), 2L)
})

test_that("an unnamed label vector may leave nodes unlabeled", {
  hg <- text_hypergraph(c(a = "salt soup night", b = "soup salt night",
                          c = "moon stars night", d = "stars moon night",
                          e = "salt bread night", f = "moon comet night"))
  fit <- hg_classify(hg, c("A", "A", "B", "B", NA, NA), holdout = 0.5,
                     seed = 1)
  expect_identical(fit$split[fit$node %in% c("e", "f")],
                   c("unlabeled", "unlabeled"))
  expect_identical(sum(fit$split == "test"), 2L)
})

test_that("the printed share is the share that was held out", {
  # one of the two labels of each class is held out whatever is asked for
  fit <- hg_classify(.rev_corpus(), c("A", "A", "B", "B"), holdout = 0.1,
                     seed = 1)
  expect_match(utils::capture.output(print(fit))[[1]],
               "2 held out \\(50% of the labeled\\)")
})

# ---- hg_snapshot(multiedges = FALSE): weights survive the collapse -------

test_that("a hyperedge without a copy keeps its membership weights", {
  d <- data.frame(v = letters[1:4], e = rep(c("x", "y"), each = 2),
                  t = c(1, 1, 2, 2), w = c(2, 3, 4, 5))
  th <- hypergraph_temporal(d, node = "v", hyperedge = "e", time = "t",
                            weight = "w")
  one <- hg_snapshot(th, at = 1, mode = "cumulative", multiedges = FALSE)
  two <- hg_snapshot(th, at = 2, mode = "cumulative", multiedges = FALSE)
  expect_identical(hg_get(one, what = "memberships")$weight, c(2, 3))
  expect_identical(hg_get(two, what = "memberships")$weight, c(2, 3, 4, 5))
  expect_identical(hg_get(two)$multiplicity, c(1L, 1L))
})

test_that("combined hyperedges carry the mean weight and their number", {
  d <- data.frame(v = c("a", "b", "a", "b", "c", "d"),
                  e = rep(c("x", "y", "z"), each = 2), t = 1,
                  w = c(2, 3, 4, 5, 6, 7))
  expected <- data.frame(node = c("a", "b", "c", "d"),
                         hyperedge = c("x", "x", "z", "z"),
                         weight = c(3, 4, 6, 7))
  for (sparse in c(FALSE, TRUE)) {
    th <- hypergraph_temporal(d, node = "v", hyperedge = "e", time = "t",
                              weight = "w", sparse = sparse)
    snap <- hg_snapshot(th, at = 1, multiedges = FALSE)
    expect_equal(hg_get(snap, what = "memberships"), expected)
    edges <- hg_get(snap)
    expect_identical(edges$multiplicity, c(2L, 1L))
    expect_identical(hg_get(snap, sort_by = "multiplicity")$hyperedge,
                     c("x", "z"))
  }
  # without weights the combined hyperedge stays binary: 49 ones divided
  # by 49 is exactly 1, where 49 times 1/49 is not
  many <- data.frame(v = rep(c("a", "b"), 49), e = rep(1:49, each = 2),
                     t = 1)
  th <- hypergraph_temporal(many, node = "v", hyperedge = "e", time = "t")
  snap <- hg_snapshot(th, at = 1, multiedges = FALSE)
  expect_identical(hg_get(snap, what = "memberships")$weight, c(1, 1))
  expect_identical(hg_get(snap)$multiplicity, 49L)
})

# ---- time comparison: whole times exactly, others to their resolution ----

test_that("timestamps of the size of 1e12 are not merged with the next", {
  th <- hypergraph_temporal(
    data.frame(v = c("a", "b"), e = c("x", "y"), t = c(1e12, 1e12 + 1)),
    node = "v", hyperedge = "e", time = "t")
  expect_identical(hg_get(hg_snapshot(th, at = 1e12))$hyperedge, "x")
  expect_identical(hg_get(hg_snapshot(th, at = 1e12, window = 1))$hyperedge,
                   "x")
  expect_identical(hg_get(hg_snapshot(th, at = 1e12 + 1))$hyperedge, "y")
  # microseconds since 1970 are whole numbers of the size of 1.7e15
  micro <- hypergraph_temporal(
    data.frame(v = c("a", "b", "c"), e = c("x", "y", "z"),
               t = 1.7e15 + 0:2),
    node = "v", hyperedge = "e", time = "t")
  expect_identical(hg_get(hg_snapshot(micro, at = 1.7e15 + 1))$hyperedge, "y")
  expect_identical(hg_growth(micro, step = 1)$n_edges, c(1L, 1L, 1L))
  # seconds since 1970 with a millisecond between two events
  milli <- hypergraph_temporal(
    data.frame(v = c("a", "b"), e = c("x", "y"), t = 1.7e9 + c(0, 0.001)),
    node = "v", hyperedge = "e", time = "t")
  expect_identical(hg_get(hg_snapshot(milli, at = 1.7e9))$hyperedge, "x")
})

test_that("a grid of decimal steps still meets the recorded times", {
  # the grid is 0.1, 0.2 and 0.1 + 2 * 0.1 = 0.30000000000000004
  th <- hypergraph_temporal(
    data.frame(v = c("a", "b", "c"), e = c("x", "y", "z"),
               t = c(0.1, 0.2, 0.3)),
    node = "v", hyperedge = "e", time = "t")
  growth <- hg_growth(th, step = 0.1)
  expect_identical(growth$n_edges, c(1L, 1L, 1L))
  expect_identical(growth$n_edges_cumulative, c(1L, 2L, 3L))
  expect_identical(.thg_time_slack(3, c(1, 2, NA)), c(0, 0, NA))
  expect_gt(.thg_time_slack(0.3, 0.3), 0)
  expect_lt(.thg_time_slack(1e12 + 0.5, 1e12), 0.01)
})

test_that("the grid of a step is that of seq(), also on a short period", {
  expect_identical(.thg_seq(0, 10, 2.5), seq(0, 10, by = 2.5))
  expect_identical(.thg_seq(1L, 10L, 3L), seq(1L, 10L, by = 3L))
  expect_identical(.thg_seq(0.1, 0.7, 0.1), seq(0.1, 0.7, by = 0.1))
  expect_identical(.thg_seq(5, 5, 1), 5)
  # seq() returns the first time alone on a period this short for its size
  expect_identical(seq(1.7e15, 1.7e15 + 2, by = 1), 1.7e15)
  expect_identical(.thg_seq(1.7e15, 1.7e15 + 2, 1), 1.7e15 + 0:2)
  expect_error(.thg_seq(5, 1, 1), class = "hypergraphs_bad_input")
  expect_error(.thg_seq(0, 1, 1e-12), class = "hypergraphs_bad_input")
  th <- hypergraph_temporal(
    data.frame(v = c("a", "b", "c"), e = c("x", "y", "z"), t = c(1, 2, 3)),
    node = "v", hyperedge = "e", time = "t")
  expect_error(hg_growth(th, start = 5, step = 1),
               class = "hypergraphs_bad_input")
})

# ---- hg_growth(components = TRUE) ----------------------------------------

test_that("components are taken over the nodes that are counted", {
  # c is in the node table and in no hyperedge: it is not counted
  th <- hypergraph_temporal(
    data.frame(v = c("a", "b"), e = "x", t = 1),
    node = "v", hyperedge = "e", time = "t", nodes = letters[1:3])
  growth <- hg_growth(th, at = 1, components = TRUE)
  expect_identical(growth$n_nodes, 2L)
  expect_identical(growth$n_components, 1L)
  expect_identical(growth$largest_component, 1)
  expect_identical(growth$diameter, 1L)
})

test_that("the diameter is the longest shortest path in any component", {
  # four nodes in one hyperedge (diameter 1) and the path u - v - w, whose
  # ends are two steps apart: the smaller component holds the longer path
  d <- data.frame(
    v = c("a", "b", "c", "d", "u", "v", "v", "w"),
    e = c("big", "big", "big", "big", "p1", "p1", "p2", "p2"), t = 1)
  th <- hypergraph_temporal(d, node = "v", hyperedge = "e", time = "t")
  growth <- hg_growth(th, at = 1, components = TRUE)
  expect_identical(growth$n_components, 2L)
  expect_identical(growth$largest_component, 4 / 7)
  expect_identical(growth$diameter, 2L)
})

# ---- seeds ---------------------------------------------------------------

test_that("consecutive seeds are checked against the largest integer", {
  hg <- .rev_corpus()
  top <- .Machine$integer.max
  expect_s3_class(hg_topics(hg, k = 2, nstart = 1, seed = top),
                  "net_hg_topics")
  expect_error(hg_topics(hg, k = 2, nstart = 2, seed = top),
               class = "hypergraphs_bad_input")
  expect_error(hg_cluster(hg, k = 2, algorithm = "symnmf", nstart = 3,
                          seed = top), class = "hypergraphs_bad_input")
  expect_identical(.ho_run_seed(top - 2L, 3L), top)
  expect_error(.ho_run_seed(top, 2L), class = "hypergraphs_bad_input")
})

test_that("the two seeds of a stability check are compared exactly", {
  hg <- .rev_corpus()
  # all.equal() calls these two equal
  tab <- hg_stability(hg, k = 2, resample = "seeds",
                      seeds = c(1e9, 1e9 + 1))
  expect_identical(nrow(tab), 1L)
  expect_error(hg_stability(hg, k = 2, resample = "seeds", seeds = c(5, 5)),
               class = "hypergraphs_bad_input")
  expect_error(hg_stability(hg, k = 2, resample = "seeds",
                            seeds = c(1.5, 2)),
               class = "hypergraphs_bad_input")
})

test_that("the topic functions keep the stream contract in parallel", {
  skip_on_cran()
  skip_on_os("windows")
  corpus <- c(a = "salt soup pepper onions", b = "soup salt stock pepper",
              c = "moon stars sky night", d = "stars moon comet sky",
              e = "onions pepper soup stock", f = "comet moon sky night")
  hg <- text_hypergraph(corpus)
  calls <- list(
    hg_topics = function(seed = NULL, parallel = TRUE) {
      hg_topics(hg, k = 2, nstart = 3, seed = seed, parallel = parallel)
    },
    hg_topic_search = function(seed = NULL, parallel = TRUE) {
      suppressWarnings(hg_topic_search(hg, k = 2:3, nstart = 2, n = 4,
                                       seed = seed, parallel = parallel))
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
    set.seed(3)
    drawn <- sample.int(.Machine$integer.max %/% 2L, 1L)
    after_draw <- get(".Random.seed", globalenv())
    seeded <- run(seed = drawn)
    after_seeded <- get(".Random.seed", globalenv())
    serial <- run(seed = drawn, parallel = FALSE)
    c(same_as_drawn_seed = identical(first, seeded),
      same_as_serial = identical(seeded, serial),
      moves_one_draw = identical(after_null, after_draw),
      seeded_keeps_stream = identical(after_seeded, after_draw))
  }, logical(4))
  expect_true(all(checked))
})

# ---- hg_cluster(): the spectrum -----------------------------------------

test_that("the sparse engine warns of a tied spectrum as the dense one does", {
  # one hyperedge of three nodes: the Laplacian eigenvalues are 0, 1, 1
  build <- function(sparse) {
    hypergraph_membership(data.frame(v = letters[1:3], e = "x"), node = "v",
                          hyperedge = "e", sparse = sparse)
  }
  expect_warning(hg_cluster(build(FALSE), k = 2, seed = 1),
                 class = "hypergraphs_tied_spectrum")
  expect_warning(hg_cluster(build(TRUE), k = 2, seed = 1),
                 class = "hypergraphs_tied_spectrum")
  values <- hg_cluster(build(TRUE), k = 2, what = "eigenvalues")$value
  expect_equal(values, c(0, 1, 1), tolerance = 1e-8)
})

test_that("asking for the eigenvalues computes no partition", {
  corpus <- c(a = "salt soup pepper onions", b = "soup salt stock pepper",
              c = "moon stars sky night", d = "stars moon comet sky",
              e = "onions pepper soup night", f = "comet moon sky night")
  dense <- text_hypergraph(corpus)
  sparse <- text_hypergraph(corpus, sparse = TRUE)
  old <- if (exists(".Random.seed", globalenv())) {
    get(".Random.seed", globalenv())
  }
  on.exit(if (is.null(old)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old, envir = globalenv())
  })
  runs <- list(
    dense = \() hg_cluster(dense, k = 2, what = "eigenvalues"),
    sparse = \() hg_cluster(sparse, k = 2, what = "eigenvalues"),
    dense_symnmf = \() hg_cluster(dense, k = 2, what = "eigenvalues",
                                  algorithm = "symnmf"),
    sparse_symnmf = \() hg_cluster(sparse, k = 2, what = "eigenvalues",
                                   algorithm = "symnmf"))
  kept <- vapply(runs, \(run) {
    set.seed(10)
    before <- get(".Random.seed", globalenv())
    run()
    identical(before, get(".Random.seed", globalenv()))
  }, logical(1))
  expect_true(all(kept))
  # the values are those of the fit that also clusters
  set.seed(1)
  fit <- .hg_cluster_fit(dense, k = 2, seed = 1)
  expect_identical(runs$dense()$value, as.numeric(fit$eigenvalues))
  full <- .thg_sparse_cluster(sparse, k = 2, type = "zhou",
                              edge_weights = NULL, nstart = 25L, seed = 1)
  expect_identical(runs$sparse()$value, as.numeric(full$eigenvalues))
})

# ---- hg_subset() on a text hypergraph ------------------------------------

test_that("the tables of a text subset count the subset", {
  hg <- .rev_corpus()
  night <- hg_subset(hg, edges = "night")
  docs <- hg_get(night, what = "documents")
  expect_identical(docs$n_tokens, rep(1L, 4))
  expect_identical(docs$n_types, rep(1L, 4))
  words <- hg_get(night, what = "vocabulary")
  expect_identical(words$word, "night")
  expect_identical(c(words$count, words$doc_freq), c(4L, 4L))

  sentences <- text_hypergraph(c(a = "salt soup. salt bread.",
                                 b = "salt moon."),
                               construction = "sentence")
  first <- hg_subset(sentences, edges = "a#1")
  words <- hg_get(first, what = "vocabulary")
  expect_identical(words$word, c("salt", "soup"))
  expect_identical(words$count, c(1L, 1L))
  expect_identical(words$doc_freq, c(1L, 1L))
  expect_identical(hg_get(first, what = "documents")$n_tokens, 2L)
  expect_identical(hg_get(first, what = "sentences")$n_tokens, 2L)
})

test_that("a subset that removes nothing leaves the text tables as built", {
  built <- list(
    bag = text_hypergraph(c(a = "salt soup night", b = "soup salt night soup",
                            c = "moon stars night"), weight = "tfidf"),
    words = text_hypergraph(c(a = "salt soup night",
                              b = "soup salt night soup",
                              c = "moon stars night"), nodes = "word"),
    sentence = text_hypergraph(c(a = "salt soup. salt bread.",
                                 b = "salt moon. night soup."),
                               construction = "sentence"))
  same <- vapply(built, \(hg) {
    whole <- hg_subset(hg, size = 1:99)
    tables <- Filter(\(what) is.data.frame(hg$text[[what]]),
                     c("documents", "vocabulary", "sentences"))
    all(vapply(tables, \(what) {
      identical(hg_get(hg, what = what), hg_get(whole, what = what))
    }, logical(1)))
  }, logical(1))
  expect_true(all(same))
})

test_that("a text subset without hyperedges prints", {
  empty <- hg_subset(.rev_corpus(), size = 99)
  expect_no_warning(shown <- utils::capture.output(print(empty)))
  expect_identical(shown[[2]], "Hyperedges: 0 (words)")
})

# ---- pairwise_network(type = "citation") ---------------------------------

test_that("a collapsed citation network is binary for a reciprocal pair", {
  hg <- hypergraph_membership(
    data.frame(v = c("b", "a"), e = c("x", "y")), node = "v",
    hyperedge = "e")
  sources <- c(x = "a", y = "b")
  collapsed <- pairwise_network(hg, type = "citation", edge_source = sources,
                                duplicate_edges = "collapse")
  expect_identical(hg_get(collapsed)$weight, 1)
  counted <- pairwise_network(hg, type = "citation", edge_source = sources,
                              duplicate_edges = "count")
  expect_identical(hg_get(counted)$weight, 2)
  directed <- pairwise_network(hg, type = "citation", edge_source = sources,
                               duplicate_edges = "collapse", directed = TRUE)
  expect_identical(hg_get(directed)$weight, c(1, 1))
})

# ---- hypergraph_window(): the size of the incidence ----------------------

test_that("an incidence beyond the integer range is refused", {
  skip_on_cran()
  # 46,342 states in a row give 46,341 distinct pairs: 2.1e9 cells
  expect_error(
    hypergraph_window(list(sprintf("s%05d", 1:46342)), window = 2),
    class = "hypergraphs_dense_too_large")
})

# ---- printed lines -------------------------------------------------------

test_that("a wrapped line is counted in columns and breaks a long word", {
  widths <- function(text) nchar(strsplit(text, "\n")[[1]], type = "width")
  # a word of 90 characters has no space to break at
  long <- .ho_wrap_line(paste("Header:", strrep("x", 90), "(tail)"), 80)
  expect_lte(max(widths(long)), 80)
  expect_identical(gsub("\n *", "", long),
                   gsub(" ", "", paste("Header:", strrep("x", 90), "(tail)")))
  # the break before a parenthesis is unchanged for a line of letters
  line <- paste0(strrep("a", 70), " (", strrep("b", 20), ")")
  expect_identical(.ho_wrap_line(line, 80),
                   paste0(strrep("a", 70), "\n  (", strrep("b", 20), ")"))
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]))
  # 41 characters that each take two columns
  wide <- .ho_wrap_line(paste0(strrep("\u754c", 41), " (ok)"), 80)
  expect_lte(max(widths(wide)), 80)
})

test_that("the header of a summary is kept whole", {
  hg <- .rev_corpus()
  old <- options(width = 40)
  on.exit(options(old))
  header <- .ho_summary_header(hg)
  expect_identical(
    header,
    "Text hypergraph: 4 documents, 5 words (documents as nodes, weight = n)")
  expect_false(isTRUE(.ho_state$whole_lines))
  expect_identical(getOption("width"), 40L)
  # a line of more than 10,000 columns is not broken while a header is read
  .ho_state$whole_lines <- TRUE
  shown <- utils::capture.output(.ho_cat(strrep("ab ", 5000), "\n", sep = ""))
  .ho_state$whole_lines <- FALSE
  .ho_state$header <- NULL
  expect_length(shown, 1L)
})

test_that("a label with a line break does not end the header of a summary", {
  dat <- data.frame(
    node = c("a", "b", "a", "c", "b", "c", "a", "b"),
    edge = c("e1", "e1", "e2", "e2", "e3", "e3", "e4", "e4"),
    g = rep(c("low\nscore", "high"), each = 4L)
  )
  hg <- hypergraph_membership(dat, node = "node", hyperedge = "edge")
  cmp <- suppressWarnings(
    hg_compare(hg, group = "g", n_perm = 9, n_boot = 9, seed = 1),
    classes = "hypergraphs_undefined_statistic")
  header <- .ho_summary_header(cmp)
  expect_false(grepl("\n", header, fixed = TRUE))
  expect_match(header, "low score", fixed = TRUE)
  expect_match(header, "high", fixed = TRUE)
  expect_null(.ho_state$header)
  shown <- utils::capture.output(summary(cmp))
  expect_match(shown[1L], "low score", fixed = TRUE)
  expect_match(shown[1L], "high", fixed = TRUE)
})

# ---- argument checks are classed -----------------------------------------

test_that("argument checks raise hypergraphs_bad_input", {
  hg <- .rev_corpus()
  expect_error(hg_subset(hg, drop_isolated = NA),
               class = "hypergraphs_bad_input")
  th <- hypergraph_temporal(data.frame(v = c("a", "b"), e = "x", t = 1),
                            node = "v", hyperedge = "e", time = "t")
  expect_error(hg_growth(th, components = NA), class = "hypergraphs_bad_input")
  expect_error(utils::capture.output(print(hg, n = 1.5)),
               class = "hypergraphs_bad_input")
  expect_error(.ho_require("`x` must be positive" = -1 > 0),
               "`x` must be positive", class = "hypergraphs_bad_input")
  # the conditions are evaluated in turn and stop at the first that fails
  expect_error(.ho_require("first" = FALSE, "second" = stop("not reached")),
               "first", class = "hypergraphs_bad_input")
  expect_null(.ho_require("holds" = TRUE, "holds too" = c(TRUE, TRUE)))
  # no check of an argument is left to stopifnot(), whose error has no class
  sources <- list.files(test_path("..", "..", "R"), full.names = TRUE)
  skip_if(!length(sources))
  left <- unlist(lapply(sources, \(file) {
    lines <- readLines(file, warn = FALSE)
    hit <- grep("stopifnot\\(", lines)
    hit <- hit[!grepl("^\\s*#", lines[hit])]
    internal <- grepl("internal:|co-occurr|inherits\\(hg", lines[hit]) |
      grepl("internal:|pairs must|strengths must|scored pairs|every scored",
            lines[pmin(hit + 1L, length(lines))])
    sprintf("%s:%d", basename(file), hit[!internal])
  }))
  expect_identical(left, character())
})

# ---- Regressions from the outside review of 0.9.1 (2026-12-28) -----------

test_that("a PageRank comparison refuses a damping its scores cannot resolve", {
  d <- data.frame(v = rep(c("a", "b"), 8), e = rep(1:8, each = 2),
                  g = rep(c("X", "Y"), each = 8))
  hg <- hypergraph_membership(d, node = "v", hyperedge = "e")
  expect_error(hg_compare(hg, group = "g", type = "pagerank", n_perm = 9,
                          n_boot = 9, damping = 1 - 1e-12, seed = 1),
               "0.9998", class = "hypergraphs_bad_input")
  # the degree is not iterated, so its comparison takes any damping
  expect_no_error(hg_compare(hg, group = "g", type = "degree", n_perm = 9,
                             n_boot = 9, damping = 1 - 1e-12, seed = 1))
})

test_that("a grid with a whole-number step does not overflow", {
  expect_identical(.thg_seq(0, 3e9, 1000000000L), c(0, 1e9, 2e9, 3e9))
  expect_identical(.thg_seq(0L, 6L, 2L), c(0L, 2L, 4L, 6L))
})

test_that("windows kept one by one are refused when they cannot be addressed", {
  skip_on_cran()
  expect_error(
    hypergraph_window(list(as.character(seq_len(50000))), window = 2,
                      collapse = FALSE),
    class = "hypergraphs_dense_too_large")
})

test_that("the seeds of a topic search are checked before any fit", {
  hg <- .rev_corpus()
  expect_error(
    hg_topic_search(hg, k = 2:3, nstart = 2, seed = .Machine$integer.max,
                    parallel = TRUE, n_cores = 2),
    "too large", class = "hypergraphs_bad_input")
  expect_error(hg_topic_search(hg, k = 2:3, nstart = 0),
               class = "hypergraphs_bad_input")
  expect_error(hg_topic_search(hg, k = 2:3, nstart = "2"),
               class = "hypergraphs_bad_input")
})

test_that("a seed a rounding error from a whole number seeds distinct runs", {
  expect_identical(vapply(1:3, \(r) .ho_run_seed(-1e-9, r), integer(1L)), 0:2)
  expect_identical(.ho_run_seed(5 + 1e-9, 2L), 6L)
  expect_identical(.ho_run_seed(7, 3L), 9L)
})

test_that("a word wider than the console is broken line by line", {
  expect_identical(.ho_break_word(strrep("a", 25), 10L, 2L),
                   c(strrep("a", 10), paste0("  ", strrep("a", 8)),
                     paste0("  ", strrep("a", 7))))
  expect_identical(.ho_break_word("short", 10L, 2L), "short")
  # a word of 100,000 characters is broken without nested calls
  long <- .ho_break_word(strrep("a", 1e5), 80L, 2L)
  expect_true(all(nchar(long) <= 80L))
  expect_identical(sum(nchar(gsub(" ", "", long))), 100000L)
  # a character two columns wide that does not fit after the indent: the
  # line is returned as it is, where it was cut into itself without end
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]))
  wide <- paste0(strrep(" ", 19), "\u754c")
  expect_identical(.ho_break_word(wide, 20L, 19L), wide)
})

test_that("a document kept without its words stays in the document table", {
  hg <- text_hypergraph(c(a = "salt", b = "soup"))
  part <- hg_subset(hg, edges = "salt", drop_isolated = FALSE)
  documents <- hg_get(part, what = "documents")
  expect_identical(documents$doc, c("a", "b"))
  expect_identical(documents$n_tokens, c(1L, 0L))
  expect_identical(documents$n_types, c(1L, 0L))
  expect_identical(hg_get(hg_subset(hg, edges = "salt"),
                          what = "documents")$doc, "a")
})

test_that("a table with one order refuses `sort_by`", {
  hg <- hypergraph_membership(
    data.frame(v = c("a", "b", "b", "c"), e = c("x", "x", "y", "y")),
    node = "v", hyperedge = "e")
  expect_error(hg_get(hg, what = "edge_data", sort_by = "size"),
               "sort_by", class = "hypergraphs_bad_input")
  expect_error(hg_get(hg, what = "sets", sort_by = "size"),
               "sort_by", class = "hypergraphs_bad_input")
})
