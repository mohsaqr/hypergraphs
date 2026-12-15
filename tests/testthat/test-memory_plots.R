testthat::skip_on_cran()

.mp_seqs <- function() {
  list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
       c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
}

.mp_cell <- function(p, row, col) {
  d <- p$data
  d$value[as.character(d$row) == row & as.character(d$col) == col]
}

test_that("plot() of a higher-order network gives next-state probabilities per memory node", {
  h <- hon(.mp_seqs(), max_order = 2)
  p <- plot(h)
  expect_s3_class(p, "ggplot")
  # by hand: after a -> b the next state is always c, after x -> b always d
  expect_identical(.mp_cell(p, "a -> b", "c"), 1)
  expect_identical(.mp_cell(p, "x -> b", "d"), 1)
  expect_true(is.na(.mp_cell(p, "a -> b", "d")))
  # rows grouped by the state they end in, shorter memory first
  rows <- levels(p$data$row)
  expect_identical(rev(rows), c("a", "b", "a -> b", "x -> b", "c", "d", "x"))
  # each memory node's probabilities sum to one
  sums <- as.vector(tapply(p$data$value, p$data$row, sum, na.rm = TRUE))
  expect_equal(sums[sums > 0], rep(1, sum(sums > 0)))
  # only the memory nodes of the named states
  only_b <- plot(h, state = "b")
  expect_setequal(levels(only_b$data$row), c("b", "a -> b", "x -> b"))
})

test_that("plot() of a higher-order network refuses unknown states and foreign arguments", {
  h <- hon(.mp_seqs(), max_order = 2)
  expect_error(plot(h, state = "zz"), class = "hypergraphs_bad_input")
  expect_error(plot(h, what = "states"), class = "hypergraphs_bad_input")
  expect_error(plot(h, colour = "red"), class = "hypergraphs_bad_input")
  mo <- memory(.mp_seqs(), order = 2, min_count = 1)
  expect_error(plot(mo, state = "b"), class = "hypergraphs_bad_input")
})

test_that("plot() of a HYPA result ranks flagged paths by adjusted score, observed against expected", {
  events <- subset(tutor_events, child <= 40)
  fit <- hypa(events, order = 2, action = "event", actor = "child",
              session = "session", time = "order")
  paths <- hg_get(fit)
  p <- plot(fit, top = 5)
  expect_s3_class(p, "ggplot")
  expect_identical(nrow(p$data), min(5L, nrow(paths)))
  # the smallest adjusted tail score is plotted at the top
  best <- paths$path[.ho_order(paths$p_adj, paths$path)][1L]
  expect_identical(rev(levels(p$data$path))[1L], best)
  # labels read as paths, with no internal separator
  expect_false(any(grepl("\x01", levels(p$data$path), fixed = TRUE)))
  expect_equal(p$data$count, paths$count[match(as.character(p$data$path), paths$path)])
  expect_equal(p$data$expected, paths$expected[match(as.character(p$data$path), paths$path)])
  expect_error(plot(fit, top = 0), class = "hypergraphs_bad_input")
  expect_error(plot(fit, colour = "red"), class = "hypergraphs_bad_input")
})

test_that("the next-state heatmap diagnoses terminal states and invalid selections", {
  h <- hon(rep(list(c("a", "b", "end")), 3))
  expect_error(plot(h, state = "end"), "no outgoing", class = "hypergraphs_bad_input")
  expect_error(plot(h, state = 1), class = "hypergraphs_bad_input")
  expect_error(plot(h, state = NA_character_), class = "hypergraphs_bad_input")
  expect_identical(.mp_cell(plot(h, state = "b"), "b", "end"), 1)
})
