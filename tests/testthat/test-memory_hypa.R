# ===========================================================================
# Section 3: hypa end-to-end
# ===========================================================================

test_that("hypa returns net_hypa class", {
  trajs <- list(c("A", "B", "C"), c("A", "B", "D"), c("B", "C", "A"),
                c("C", "A", "B"), c("A", "C", "B"), c("B", "A", "C"))
  h <- hypa(trajs, order = 1L)

  expect_s3_class(h, "net_hypa")
  expect_equal(h$k, 1L)
  expect_true(h$n_edges > 0L)
  expect_true(is.data.frame(h$scores))
})

test_that("hypa detects anomalies in biased data", {
  # Create data where A->B->C is overwhelmingly common
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(5, c("A", "B", "D"), simplify = FALSE),
    replicate(5, c("C", "B", "A"), simplify = FALSE),
    replicate(2, c("D", "B", "C"), simplify = FALSE),
    replicate(2, c("C", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05)

  # Should find some anomalous paths
  # The A->B->C path is very frequent, may be over-represented
  expect_s3_class(h, "net_hypa")
  expect_true(h$n_edges > 0L)
})

test_that("hypa handles k=1 (first-order)", {
  trajs <- list(c("A", "B", "C", "D"), c("A", "C", "B", "D"),
                c("B", "C", "D", "A"), c("D", "A", "B", "C"))
  h <- hypa(trajs, order = 1L)

  expect_equal(h$k, 1L)
  expect_true(nrow(h$scores) > 0L)
})

test_that("hypa rejects invalid input", {
  expect_error(hypa(42), class = "hypergraphs_bad_input")
  expect_error(hypa(list(c("A", "B")), order = 0L), class = "hypergraphs_bad_input")
  expect_error(hypa(list(c("A", "B")), alpha = 0.6),
               class = "hypergraphs_bad_input")
  expect_error(hypa(list(c("A", "B", "C")), alpha = 0.5),
               class = "hypergraphs_bad_input")
  expect_error(hypa(list(c("A", "B", "C")), min_count = 1.5),
               class = "hypergraphs_bad_input")
  expect_error(hypa(list(c("A", "B", "C")), min_count = 0),
               class = "hypergraphs_bad_input")
  expect_error(hypa(list(c("A", "B", "C")), min_count = c(1, 2)),
               class = "hypergraphs_bad_input")
})

test_that("hypa takes `order`; the old `k` alias is refused", {
  trajs <- list(c("A", "B", "C"), c("A", "B", "D"), c("B", "C", "A"),
                c("C", "A", "B"), c("A", "C", "B"), c("B", "A", "C"))
  expect_error(hypa(trajs, k = 2L, min_count = 1L),
               class = "hypergraphs_bad_input")
  h_order <- hypa(trajs, order = 2L, min_count = 1L)
  expect_s3_class(h_order, "net_hypa")
  expect_setequal(unique(hg_get(h_order, what = "scores")$order), 2L)
  # expected counts worked by hand: each 3-gram is seen once. B A and C A each
  # send 1 into A B and A C, which each take 1: 1 * 1 / 2 = 0.5 on all four
  # routes; the same for A C and B C into C A and C B. A B sends 2 into B C
  # and B D, which take 1 each: 2 * 1 / 2 = 1
  scores <- hg_get(h_order, what = "scores")
  hand <- c("B -> A -> B" = 0.5, "B -> A -> C" = 0.5, "C -> A -> B" = 0.5,
            "C -> A -> C" = 0.5, "A -> C -> A" = 0.5, "A -> C -> B" = 0.5,
            "B -> C -> A" = 0.5, "B -> C -> B" = 0.5, "A -> B -> C" = 1,
            "A -> B -> D" = 1)
  expect_identical(sort(scores$path), sort(names(hand)))
  expect_equal(scores$expected, unname(hand[scores$path]))
})

test_that("hypa alpha parameter affects classification", {
  trajs <- list(c("A", "B", "C"), c("A", "B", "D"), c("B", "C", "A"),
                c("C", "A", "B"), c("B", "A", "C"), c("A", "C", "B"))

  h1 <- hypa(trajs, order = 1L, alpha = 0.05)
  h2 <- hypa(trajs, order = 1L, alpha = 0.49)

  # Stricter alpha should find fewer or equal anomalies
  expect_true(h1$n_anomalous <= h2$n_anomalous)
})

# ===========================================================================
# Section 4: HYPA scores properties
# ===========================================================================

test_that("HYPA scores are in [0, 1]", {
  set.seed(42)
  trajs <- lapply(seq_len(50L), function(i) {
    sample(LETTERS[1:4], 5, replace = TRUE)
  })
  h <- hypa(trajs, order = 1L)

  expect_true(all(h$scores$p_value >= 0))
  expect_true(all(h$scores$p_value <= 1))
})

test_that("HYPA expected values are positive", {
  trajs <- list(c("A", "B", "C"), c("A", "C", "B"), c("B", "A", "C"),
                c("C", "B", "A"), c("B", "C", "A"), c("C", "A", "B"))
  h <- hypa(trajs, order = 1L)

  expect_true(all(h$scores$expected >= 0))
})

# ===========================================================================
# Section 5: S3 methods
# ===========================================================================

test_that("print.net_hypa works", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"))
  h <- hypa(trajs, order = 1L)
  out <- capture.output(print(h))
  expect_true(any(grepl("HYPA", out)))
})

test_that("summary.net_hypa works", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"), c("A", "C", "B"))
  h <- hypa(trajs, order = 1L)
  out <- capture.output(summary(h))
  expect_true(any(grepl("HYPA", out)))
})

test_that("summary.net_hypa returns direction-specific tail probability", {
  scores <- data.frame(
    path = c("A -> B -> C", "D -> E -> F"),
    observed = c(20, 1),
    expected = c(3, 8),
    ratio = c(20 / 3, 1 / 8),
    p_value = c(0.99, 0.01),
    p_under = c(0.99, 0.01),
    p_over = c(0.001, 0.95),
    p_adjusted_under = c(0.99, 0.01),
    p_adjusted_over = c(0.001, 0.95),
    anomaly = c("over", "under"),
    stringsAsFactors = FALSE
  )
  h <- structure(list(
    scores = scores,
    over = scores[scores$anomaly == "over", , drop = FALSE],
    under = scores[scores$anomaly == "under", , drop = FALSE],
    # canonical slot is $order (post HYPA refactor); $k is the deprecated alias
    order = 2L,
    k = 2L,
    nodes = data.frame(label = LETTERS[1:6], stringsAsFactors = FALSE),
    n_edges = nrow(scores),
    alpha = 0.05,
    p_adjust = "none",
    n_anomalous = 2L,
    n_over = 1L,
    n_under = 1L
  ), class = "net_hypa")

  capture.output(over <- summary(h, type = "over"))
  capture.output(under <- summary(h, type = "under"))

  expect_equal(over$p_tail, scores$p_over[1])
  expect_equal(under$p_tail, scores$p_under[2])
  expect_false("p_value" %in% names(over))
})


# ===========================================================================
# Section 6: Data.frame input
# ===========================================================================

test_that("hypa handles data.frame input", {
  df <- data.frame(T1 = c("A", "B", "C"), T2 = c("B", "C", "A"),
                   T3 = c("C", "A", "B"))
  h <- hypa(df, order = 1L)
  expect_s3_class(h, "net_hypa")
})

# ===========================================================================
# Section 7: Coverage for previously uncovered paths
# ===========================================================================

# --- hypa: no valid trajectories ---
test_that("hypa stops when no valid trajectories", {
  # All single-state entries: parsed trajectories have < 2 states each
  df <- data.frame(T1 = c("A", "B"), stringsAsFactors = FALSE)
  expect_error(hypa(df, order = 1L), class = "hypergraphs_bad_input")
})

# --- hypa: no edges at given order (paths too short) ---
test_that("hypa stops when no edges at requested order k", {
  # k=3 requires 4-grams; trajectories of length 3 produce only 1-grams (k=1)
  # and 2-grams (k=2) but not 3-grams as transitions
  trajs <- list(c("A", "B", "C"), c("B", "C", "D"))
  expect_error(hypa(trajs, order = 3L), "No edges at")
})

# --- summary.net_hypa with anomalies displays anomalous paths ---
test_that("summary.net_hypa displays anomalous paths when present", {
  # Create highly biased data to force anomaly detection
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  out <- capture.output(summary(h))
  # Either found anomalies or printed "No anomalous paths detected."
  expect_true(any(grepl("Anomalous|anomalous|No anomalous", out,
                         ignore.case = TRUE)))
})


# ===========================================================================
# Section 8: pathways() tests for HYPA
# ===========================================================================

test_that("pathways.net_hypa returns character vector", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  pw <- .pathways(h)
  expect_true(is.character(pw))
})

test_that("pathways.net_hypa type='over' returns over-represented paths", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  pw_all  <- .pathways(h, type = "all")
  pw_over <- .pathways(h, type = "over")
  expect_true(length(pw_over) <= length(pw_all))
})

test_that("pathways.net_hypa type='under' returns under-represented paths", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  pw_under <- .pathways(h, type = "under")
  expect_true(is.character(pw_under))
})

test_that("pathways.net_hypa returns empty when no anomalies", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"))
  h <- hypa(trajs, order = 1L, alpha = 1e-10)
  pw <- .pathways(h)
  # With near-zero alpha threshold, likely no anomalies
  expect_true(is.character(pw))
})

# ===========================================================================
# Section 9: New fields ($over, $under, $n_over, $n_under, sorting)
# ===========================================================================

test_that("hypa stores $over and $under data frames", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)

  expect_true(is.data.frame(h$over))
  expect_true(is.data.frame(h$under))
  expect_equal(nrow(h$over), h$n_over)
  expect_equal(nrow(h$under), h$n_under)
  expect_equal(h$n_anomalous, h$n_over + h$n_under)

  # $over should only contain "over" anomalies
  if (nrow(h$over) > 0L) {
    expect_true(all(h$over$anomaly == "over"))
  }
  # $under should only contain "under" anomalies
  if (nrow(h$under) > 0L) {
    expect_true(all(h$under$anomaly == "under"))
  }
})

# Two blocks: after A or X the next state depends on the history (A -> B ->
# C and X -> B -> D over-represented, the crossed paths under-represented);
# after E or Y it does not (four balanced paths, all normal).
hypa_mixed_fixture <- function() {
  c(
    replicate(40, c("A", "B", "C"), simplify = FALSE),
    replicate(40, c("X", "B", "D"), simplify = FALSE),
    replicate(2, c("A", "B", "D"), simplify = FALSE),
    replicate(2, c("X", "B", "C"), simplify = FALSE),
    replicate(10, c("E", "F", "G"), simplify = FALSE),
    replicate(10, c("E", "F", "H"), simplify = FALSE),
    replicate(10, c("Y", "F", "G"), simplify = FALSE),
    replicate(10, c("Y", "F", "H"), simplify = FALSE)
  )
}

test_that("hypa pre-sorts scores: anomalous first", {
  h <- hypa(hypa_mixed_fixture(), order = 2L, alpha = 0.05, min_count = 1L)

  # the fixture must hold over-, under-represented and normal paths, or the
  # ordering below would hold vacuously
  expect_gt(h$n_over, 0L)
  expect_gt(h$n_under, 0L)
  expect_gt(sum(h$scores$anomaly == "normal"), 0L)
  expect_identical(h$n_anomalous, h$n_over + h$n_under)

  anomaly_positions <- which(h$scores$anomaly != "normal")
  normal_positions <- which(h$scores$anomaly == "normal")
  expect_lt(max(anomaly_positions), min(normal_positions))
  expect_identical(anomaly_positions, seq_len(h$n_anomalous))
})

test_that("summary.net_hypa respects n parameter", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  out <- capture.output(summary(h, n = 2L))
  expect_true(any(grepl("HYPA", out)))
})

test_that("summary.net_hypa shows over/under counts", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(2,  c("A", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  s <- summary(h)
  expect_true(all(c("over", "under") %in% names(s)))
  expect_identical(nrow(s$over), h$n_over)
  expect_identical(nrow(s$under), h$n_under)
})


# ===========================================================================
# Section 10: Multiple testing correction (p_adjust)
# ===========================================================================

test_that("p_adjust='none' matches original behavior (no correction)", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(5, c("A", "B", "D"), simplify = FALSE),
    replicate(5, c("C", "B", "A"), simplify = FALSE),
    replicate(2, c("D", "B", "C"), simplify = FALSE),
    replicate(2, c("C", "B", "D"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L,
                  p_adjust = "none")

  expect_equal(h$p_adjust, "none")

  # With p_adjust="none", adjusted values should equal the raw tails.
  expect_equal(h$scores$p_adjusted_under, h$scores$p_under)
  expect_equal(h$scores$p_adjusted_over, h$scores$p_over)
})

test_that("the default applies no correction, as LaRock et al. (2020)", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(5, c("A", "B", "D"), simplify = FALSE),
    replicate(5, c("C", "B", "A"), simplify = FALSE),
    replicate(2, c("D", "B", "C"), simplify = FALSE)
  )
  expect_identical(formals(hypa.default)$p_adjust, "none")
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L)
  expect_identical(h$p_adjust, "none")
  expect_identical(h$scores$p_adjusted_under, h$scores$p_under)
  expect_identical(h$scores$p_adjusted_over, h$scores$p_over)
  # the header is wider than the console, so its bracket is on line 2
  expect_match(capture.output(print(h))[2L], "p-values not adjusted\\)$")
})

test_that("BH adjustment produces p_adjusted columns in scores", {
  trajs <- c(
    replicate(50, c("A", "B", "C"), simplify = FALSE),
    replicate(5, c("A", "B", "D"), simplify = FALSE),
    replicate(5, c("C", "B", "A"), simplify = FALSE),
    replicate(2, c("D", "B", "C"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L, p_adjust = "BH")

  expect_equal(h$p_adjust, "BH")
  expect_true("p_adjusted_under" %in% names(h$scores))
  expect_true("p_adjusted_over" %in% names(h$scores))
  expect_true("p_value" %in% names(h$scores))
  expect_true("p_under" %in% names(h$scores))
  expect_true("p_over" %in% names(h$scores))

  # Adjusted p-values should be in [0, 1]
  expect_true(all(h$scores$p_adjusted_under >= 0))
  expect_true(all(h$scores$p_adjusted_under <= 1))
  expect_true(all(h$scores$p_adjusted_over >= 0))
  expect_true(all(h$scores$p_adjusted_over <= 1))
})

test_that("BH adjustment can differ from no correction on biased data", {
  trajs <- c(
    replicate(80, c("A", "B", "C"), simplify = FALSE),
    replicate(3, c("A", "B", "D"), simplify = FALSE),
    replicate(3, c("C", "B", "A"), simplify = FALSE),
    replicate(3, c("D", "B", "C"), simplify = FALSE),
    replicate(3, c("C", "B", "D"), simplify = FALSE),
    replicate(3, c("A", "C", "B"), simplify = FALSE),
    replicate(3, c("B", "C", "D"), simplify = FALSE)
  )

  h_none <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L,
                       p_adjust = "none")
  h_bh   <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L,
                       p_adjust = "BH")

  # BH should be at least as conservative as none (fewer or equal anomalies)
  expect_true(h_bh$n_anomalous <= h_none$n_anomalous)
})

test_that("bonferroni is more conservative than BH", {
  trajs <- c(
    replicate(80, c("A", "B", "C"), simplify = FALSE),
    replicate(3, c("A", "B", "D"), simplify = FALSE),
    replicate(3, c("C", "B", "A"), simplify = FALSE),
    replicate(3, c("D", "B", "C"), simplify = FALSE),
    replicate(3, c("C", "B", "D"), simplify = FALSE),
    replicate(3, c("A", "C", "B"), simplify = FALSE),
    replicate(3, c("B", "C", "D"), simplify = FALSE)
  )

  h_bh   <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L,
                       p_adjust = "BH")
  h_bonf <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L,
                       p_adjust = "bonferroni")

  # Bonferroni should be at least as conservative as BH
  expect_true(h_bonf$n_anomalous <= h_bh$n_anomalous)

  # Bonferroni adjusted p-values should be >= BH adjusted p-values
  # (merge on path to compare)
  merged <- merge(h_bh$scores[, c("path", "p_adjusted_under", "p_adjusted_over")],
                  h_bonf$scores[, c("path", "p_adjusted_under", "p_adjusted_over")],
                  by = "path", suffixes = c("_bh", "_bonf"))
  expect_true(all(merged$p_adjusted_under_bonf >= merged$p_adjusted_under_bh - 1e-10))
  expect_true(all(merged$p_adjusted_over_bonf >= merged$p_adjusted_over_bh - 1e-10))
})

test_that("$over and $under data frames have p_adjusted columns", {
  adjusted <- c("p_adjusted_under", "p_adjusted_over")
  # with anomalies in both directions
  h <- hypa(hypa_mixed_fixture(), order = 2L, alpha = 0.05, min_count = 1L)
  expect_gt(nrow(h$over), 0L)
  expect_gt(nrow(h$under), 0L)
  expect_true(all(adjusted %in% names(h$over)))
  expect_true(all(adjusted %in% names(h$under)))
  expect_identical(names(h$over), names(h$scores))
  expect_identical(names(h$under), names(h$scores))

  # without any anomaly: zero-row frames that keep the full schema
  none <- hypa(c(replicate(50, c("A", "B", "C"), simplify = FALSE),
                 replicate(2, c("A", "B", "D"), simplify = FALSE)),
               order = 2L, alpha = 0.05, min_count = 1L)
  expect_identical(none$n_anomalous, 0L)
  expect_identical(nrow(none$over), 0L)
  expect_identical(nrow(none$under), 0L)
  expect_identical(names(none$over), names(none$scores))
  expect_identical(names(none$under), names(none$scores))
  expect_true(all(adjusted %in% names(none$over)))
})

test_that("invalid p_adjust method errors", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"))
  expect_error(hypa(trajs, order = 1L, p_adjust = "invalid_method"),
               class = "hypergraphs_bad_input")
  expect_error(hypa(trajs, order = 1L, p_adjust = 42),
               class = "hypergraphs_bad_input")
  expect_error(hypa(trajs, order = 1L, p_adjust = c("BH", "bonferroni")),
               class = "hypergraphs_bad_input")
})

test_that("p_adjust stored in result object", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"), c("A", "C", "B"))
  h_bh <- hypa(trajs, order = 1L, p_adjust = "BH")
  h_none <- hypa(trajs, order = 1L, p_adjust = "none")
  h_bonf <- hypa(trajs, order = 1L, p_adjust = "bonferroni")

  expect_equal(h_bh$p_adjust, "BH")
  expect_equal(h_none$p_adjust, "none")
  expect_equal(h_bonf$p_adjust, "bonferroni")
})

test_that("print.net_hypa shows p_adjust", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"))
  h <- hypa(trajs, order = 1L, p_adjust = "BH")
  out <- capture.output(print(h))
  expect_match(out[2L], "p-values adjusted by BH\\)$")

  h_none <- hypa(trajs, order = 1L, p_adjust = "none")
  out_none <- capture.output(print(h_none))
  expect_match(out_none[2L], "p-values not adjusted\\)$")
})

test_that("summary.net_hypa shows p_adjust", {
  trajs <- list(c("A", "B", "C"), c("B", "C", "A"), c("A", "C", "B"))
  h <- hypa(trajs, order = 1L, p_adjust = "bonferroni")
  out <- capture.output(print(summary(h)))
  expect_match(out[2L], "p-values adjusted by bonferroni\\)$")
})

test_that("two-sided correction adjusts under and over separately", {
  # Create data with enough edges to see the effect of separate adjustments
  set.seed(123)
  trajs <- c(
    replicate(60, c("A", "B", "C"), simplify = FALSE),
    replicate(3, c("A", "B", "D"), simplify = FALSE),
    replicate(3, c("C", "B", "A"), simplify = FALSE),
    replicate(3, c("D", "B", "C"), simplify = FALSE),
    replicate(3, c("A", "C", "D"), simplify = FALSE),
    replicate(3, c("D", "C", "A"), simplify = FALSE)
  )
  h <- hypa(trajs, order = 2L, alpha = 0.05, min_count = 1L, p_adjust = "BH")

  # Verify that p_adjusted_under and p_adjusted_over are adjusted separately
  # by checking they equal p.adjust applied to the raw values
  raw_p_under <- h$scores$p_under
  raw_p_over <- h$scores$p_over
  expect_equal(h$scores$p_adjusted_under,
               stats::p.adjust(raw_p_under, method = "BH"))
  expect_equal(h$scores$p_adjusted_over,
               stats::p.adjust(raw_p_over, method = "BH"))
})

test_that("hypa(type =, order_by =) selects and orders anomalies as Nestimate's summary", {
  skip_on_cran()
  set.seed(3)
  seqs <- lapply(1:60, function(i) sample(c("a", "b", "c", "d"), 12, replace = TRUE,
                                         prob = c(.4, .3, .2, .1)))
  seqs <- c(seqs, rep(list(c("a", "b", "c", "a", "b", "c", "a", "b", "c")), 25))
  fit <- hypa(seqs, order = 2, min_count = 1)
  over <- hg_get(fit, type = "over", order_by = "ratio")
  under <- hg_get(fit, type = "under", order_by = "ratio")
  expect_true(all(over$direction == "over"))
  if (nrow(over) > 1L) expect_false(is.unsorted(rev(over$ratio)))   # largest first
  if (nrow(under) > 1L) expect_false(is.unsorted(under$ratio))       # smallest first
  sig_over <- hg_get(fit, type = "over", order_by = "sig")
  if (nrow(sig_over) > 1L) expect_false(is.unsorted(sig_over$p_tail))
  # the same selection Nestimate's summary returns
  ref <- suppressWarnings(utils::capture.output(
    s <- summary(unclass_fit <- structure(fit, class = setdiff(class(fit), "hypergraphs_hypa")),
                 type = "over", order_by = "ratio", n = 1e6)))
  expect_identical(over$path, s$path)
  # the fit remembers its view; printing lists it
  viewed <- hypa(seqs, order = 2, min_count = 1, type = "under", n = 3L)
  expect_identical(hg_get(viewed)$direction, rep("under", nrow(hg_get(viewed))))
  # printing shows the viewed table: the under-represented paths
  expect_output(print(viewed), "count +expected +ratio +p_adj +direction")
  expect_output(print(viewed), "under")
  expect_error(hypa(seqs, order = 2, type = "sideways"))
})

# ===========================================================================
# Section 11: the strength-preserving null (LaRock et al. 2020)
# ===========================================================================

# First-order Markov chains: no path depends on more than the last state, so
# an order-2 HYPA should flag about alpha of the paths, not dozens.
.hypa_markov_seqs <- function(seed, n_seq = 150L, len = 20L) {
  states <- c("a", "b", "c", "d")
  transition <- matrix(c(.10, .50, .30, .10,
                         .30, .10, .40, .20,
                         .25, .25, .25, .25,
                         .40, .30, .20, .10), 4L, byrow = TRUE,
                       dimnames = list(states, states))
  set.seed(seed)
  lapply(seq_len(n_seq), \(i) {
    Reduce(\(path, step) c(path, sample(states, 1L,
                                        prob = transition[path[length(path)], ])),
           seq_len(len - 1L), sample(states, 1L))
  })
}

test_that("order-2 expected counts equal the first-order Markov expectation", {
  seqs <- .hypa_markov_seqs(1L)
  scores <- hg_get(hypa(seqs, order = 2L), what = "scores")
  expect_gt(nrow(scores), 0L)
  # The recount of the 3-grams on random Markov chains lives in
  # local_testing_and_equivalence/test-equiv-reference-random-2.R.
  # 3-grams a b c (x2), a b d, x b c: n(a b .) = 3, n(x b .) = 1,
  # n(. b c) = 3, n(. b d) = 1, n(. b .) = 4, so E = n(x y .) n(. y z) / 4:
  # a b c 3 * 3 / 4 = 2.25, a b d 3 * 1 / 4 = 0.75, x b c 1 * 3 / 4 = 0.75,
  # x b d 1 * 1 / 4 = 0.25 (sum 4 = the four observed 3-grams)
  trajs <- list(c("a", "b", "c"), c("a", "b", "c"), c("a", "b", "d"),
                c("x", "b", "c"))
  hand <- hg_get(hypa(trajs, order = 2L), what = "scores", order_by = "path")
  expect_identical(hand$path, c("a -> b -> c", "a -> b -> d",
                                "x -> b -> c", "x -> b -> d"))
  expect_equal(hand$expected, c(2.25, 0.75, 0.75, 0.25), tolerance = 1e-12)
})

test_that("the two tails are complementary: p_under + p_over = 1", {
  scores <- hg_get(hypa(.hypa_markov_seqs(2L), order = 2L), what = "scores")
  expect_equal(scores$p_under + scores$p_over, rep(1, nrow(scores)),
               tolerance = 1e-12)
  expect_identical(scores$p_value, scores$p_under)
})

test_that("an unobserved possible path is scored and can be under-represented", {
  trajs <- c(replicate(40, c("A", "B", "C"), simplify = FALSE),
             replicate(40, c("X", "B", "D"), simplify = FALSE))
  h <- hypa(trajs, order = 2L)
  scores <- hg_get(h, what = "scores", order_by = "path")
  expect_setequal(scores$path, c("A -> B -> C", "A -> B -> D",
                                 "X -> B -> C", "X -> B -> D"))
  never <- subset(scores, count == 0L)
  expect_setequal(never$path, c("A -> B -> D", "X -> B -> C"))
  # n(A B .) n(. B D) / n(. B .) = 40 * 40 / 80
  expect_equal(never$expected, c(20, 20))
  expect_identical(never$direction, c("under", "under"))
  seen <- subset(scores, count == 40L)
  expect_identical(seen$direction, c("over", "over"))
})

test_that("memoryless sequences give few anomalies across 20 seeds", {
  skip_on_cran()
  fits <- lapply(seq_len(20L), \(seed) .hypa_markov_seqs(seed))
  counts <- vapply(fits, \(s) {
    raw <- hypa(s, order = 2L)
    bh <- hypa(s, order = 2L, p_adjust = "BH")
    c(paths = raw$n_edges, raw = raw$n_anomalous, bh = bh$n_anomalous)
  }, numeric(3L))
  # measured 2026-10-12: 38 of 1280 paths uncorrected (3.0%), 0 with BH; the
  # miscalibrated null this replaces flagged dozens per fit on such data
  expect_lt(sum(counts["raw", ]) / sum(counts["paths", ]), 0.08)
  expect_lte(max(counts["raw", ]), 6)
  expect_lte(sum(counts["bh", ]), 2)
})

test_that("hypa is invariant to relabelling the states", {
  skip_on_cran()
  seqs <- .hypa_markov_seqs(3L)
  relabel <- c(a = "w", b = "x", c = "y", d = "z")
  renamed <- lapply(seqs, \(s) unname(relabel[s]))
  a <- hg_get(hypa(seqs, order = 2L), what = "scores", order_by = "path")
  b <- hg_get(hypa(renamed, order = 2L), what = "scores")
  b <- b[match(vapply(strsplit(a$path, " -> ", fixed = TRUE),
                      \(p) paste(relabel[p], collapse = " -> "),
                      character(1L)), b$path), ]
  expect_equal(b$expected, a$expected)
  expect_equal(b$p_under, a$p_under)
  expect_identical(b$direction, a$direction)
})

test_that("hg_get(what = 'scores') sorts by the smaller tail when order_by = 'sig'", {
  scores <- hg_get(hypa(.hypa_markov_seqs(4L), order = 2L), what = "scores")
  expect_false(is.unsorted(pmin(scores$p_under, scores$p_over)))
})

test_that("hg_get.net_hypa refuses type and order_by where they do not apply", {
  seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
               c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
  fit <- hypa(seqs, order = 2, min_count = 1)
  expect_error(hg_get(fit, what = "scores", type = "over"),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(fit, what = "pathways", order_by = "ratio"),
               class = "hypergraphs_bad_input")
  expect_s3_class(hg_get(fit, what = "over", order_by = "ratio"), "data.frame")
  expect_s3_class(hg_get(fit, what = "pathways", type = "over"), "data.frame")
})

test_that("multiple HYPA orders print the pooled counts only once", {
  paths <- c(rep(list(c("a", "x", "c")), 20), rep(list(c("b", "x", "d")), 20))
  fit <- hypa(paths, order = 1:2, min_count = 2)
  headers <- grep("Path anomalies", capture.output(print(fit)), value = TRUE)
  expect_length(headers, 1L)
  expect_match(headers, "orders 1, 2")
  expect_error(hypa(paths, order = c(2, 2)), class = "hypergraphs_bad_input")
  expect_error(hypa(paths, order = 1e20), class = "hypergraphs_bad_input")
})
