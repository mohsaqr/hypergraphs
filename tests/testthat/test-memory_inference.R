# ---- hg_bootstrap() / hg_compare() tests --------------------------------

.hi_det_seqs <- function(n = 6L) {
  replicate(n, c("a", "b", "c", "a", "b", "c"), simplify = FALSE)
}

.hi_planted <- function(n_each = 8L) {
  c(replicate(n_each, rep(c("a", "b", "c"), 5), simplify = FALSE),
    replicate(n_each, rep(c("x", "b", "d"), 5), simplify = FALSE))
}

test_that("weighted count aggregation equals re-counting the multiset", {
  skip_on_cran()
  set.seed(21)
  trajectories <- replicate(6, sample(letters[1:4], 10, replace = TRUE),
                            simplify = FALSE)
  sc <- hypergraphs:::.hi_seq_counts(trajectories, max_order = 3L)
  results <- lapply(1:10, function(i) {
    w <- sample(0:3, 6, replace = TRUE)
    if (sum(w) == 0L) w[1L] <- 1L
    env_fast <- hypergraphs:::.hi_count_env(sc, w)
    # genuine exception to the no-loop rule is not needed: rep() expands
    # the multiset that the slow reference re-counts
    multiset <- rep(trajectories, times = w)
    env_slow <- hypergraphs:::.hon_build_observations(multiset, 3L)
    keys <- sort(ls(env_slow))
    expect_identical(sort(ls(env_fast)), keys)
    for (k in keys) {
      # loop over keys: comparing two environments key by key
      fast <- env_fast[[k]]
      slow <- env_slow[[k]]
      expect_identical(fast[sort(names(fast))], slow[sort(names(slow))])
    }
    w
  })
  expect_length(results, 10L)
})

test_that("deterministic sequences give degenerate CIs and full support", {
  bs <- hg_bootstrap(.hi_det_seqs(), n_boot = 100, max_order = 2, seed = 1)
  df <- hg_get(bs)
  expect_true(all(df$probability == 1))
  expect_true(all(df$ci_lower == 1) && all(df$ci_upper == 1))
  expect_true(all(df$support == 1))
  expect_identical(unique(df$n_boot_used), 100L)
})

test_that("planted second-order rules have high bootstrap support", {
  skip_on_cran()
  bs <- hg_bootstrap(.hi_planted(), n_boot = 200, max_order = 3, seed = 2)
  ho <- hg_get(bs, order_min = 2)
  expect_identical(sort(ho$from), c("a -> b", "x -> b"))
  expect_true(all(ho$support > 0.9))
  expect_true(all(ho$probability == 1))
})

test_that("bootstrap CI covers a known conditional probability", {
  # iid states: P(next = 'b' | current = 'a') equals the marginal P('b')
  skip_on_cran()
  p_b <- 0.6
  covered <- vapply(1:10, function(s) {
    set.seed(1000 + s)
    seqs <- replicate(12, sample(c("a", "b"), 40, replace = TRUE,
                                 prob = c(1 - p_b, p_b)),
                      simplify = FALSE)
    bs <- hg_bootstrap(seqs, n_boot = 200, max_order = 1, seed = s)
    df <- subset(hg_get(bs), from == "a" & to == "b")
    df$ci_lower <= p_b && p_b <= df$ci_upper
  }, logical(1L))
  # 95% nominal coverage: allow at most 2 misses in 10 seeded runs
  expect_gte(sum(covered), 8L)
})

test_that("observed probabilities match a hand count", {
  seqs <- list(c("a", "b", "a", "c"), c("a", "b", "a", "b"))
  bs <- hg_bootstrap(seqs, n_boot = 20, max_order = 1, seed = 3)
  bs_table <- hg_get(bs)
  df <- subset(bs_table, from == "a")
  # transitions from 'a': a->b (3), a->c (1)
  expect_identical(df$count, c(3L, 1L))
  expect_equal(df$probability, c(0.75, 0.25), tolerance = 1e-12)
})

test_that("parallel and serial bootstrap are identical under a seed", {
  skip_on_cran()
  set.seed(10)
  seqs <- replicate(8, sample(c("a", "b", "c"), 15, replace = TRUE),
                    simplify = FALSE)
  b_ser <- hg_bootstrap(seqs, n_boot = 60, max_order = 2, seed = 9)
  b_par <- hg_bootstrap(seqs, n_boot = 60, max_order = 2, seed = 9,
                         parallel = TRUE)
  expect_identical(b_ser$edges, b_par$edges)
  b_rep <- hg_bootstrap(seqs, n_boot = 60, max_order = 2, seed = 9)
  expect_identical(b_ser$edges, b_rep$edges)
})

test_that("a killed bootstrap or permutation worker is rerun, not dropped", {
  skip_on_cran()
  skip_on_os("windows")
  set.seed(10)
  seqs <- replicate(8, sample(c("a", "b", "c"), 15, replace = TRUE),
                    simplify = FALSE)
  b_ser <- hg_bootstrap(seqs, n_boot = 20, max_order = 2, seed = 9)
  model <- hon(seqs, group = rep(c("x", "y"), each = 4), max_order = 2)
  c_ser <- hg_compare(model, n_perm = 20, seed = 9)
  # every forked worker kills itself; the serial rerun in the parent
  # computes the replicates normally
  parent <- Sys.getpid()
  real <- .hon_build_distributions
  local_mocked_bindings(.hon_build_distributions = \(...) {
    if (Sys.getpid() != parent) tools::pskill(Sys.getpid())
    real(...)
  })
  expect_warning(
    b_par <- hg_bootstrap(seqs, n_boot = 20, max_order = 2, seed = 9,
                          parallel = TRUE),
    class = "hypergraphs_parallel_fallback")
  expect_identical(b_par$edges, b_ser$edges)
  expect_warning(
    c_par <- hg_compare(model, n_perm = 20, seed = 9, parallel = TRUE),
    class = "hypergraphs_parallel_fallback")
  expect_identical(c_par$global, c_ser$global)
  expect_identical(c_par$edges, c_ser$edges)
})

test_that("long and list input give the same bootstrap", {
  seqs <- list(s1 = rep(c("a", "b", "c"), 4), s2 = rep(c("a", "b", "c"), 4),
               s3 = rep(c("c", "b", "a"), 4), s4 = rep(c("c", "b", "a"), 4))
  long <- data.frame(
    code = unlist(seqs, use.names = FALSE),
    id   = rep(names(seqs), times = lengths(seqs)),
    t    = unlist(lapply(lengths(seqs), seq_len), use.names = FALSE),
    stringsAsFactors = FALSE
  )
  b_list <- hg_bootstrap(seqs, n_boot = 50, max_order = 2, seed = 4)
  b_long <- hg_bootstrap(long, action = "code", actor = "id", time = "t",
                          n_boot = 50, max_order = 2, seed = 4)
  expect_identical(b_list$edges, b_long$edges)
})


# hg_compare() takes a group model; build one from two lists of sequences.
.pair <- function(x, y, max_order, labels = c("x", "y")) {
  hon(c(x, y), group = rep(labels, c(length(x), length(y))),
      max_order = max_order)
}

test_that("hg_compare detects a planted rule difference", {
  skip_on_cran()
  x <- replicate(10, rep(c("a", "b", "c"), 5), simplify = FALSE)
  y <- replicate(10, rep(c("a", "b", "d"), 5), simplify = FALSE)
  cmp <- hg_compare(.pair(x, y, 2, c("early", "late")), n_perm = 199,
                    seed = 4)
  expect_lt(cmp$global$p_value, 0.05)
  sig <- hg_get(cmp, significant = TRUE)
  expect_true(all(c("c", "d") %in% sig$to))
  expect_equal(subset(sig, to == "c")$diff, 1, tolerance = 1e-12)
  expect_identical(names(cmp$n_trajectories), c("early", "late"))
  # the global test is one row of hg_get(), equal to the stored values
  global <- hg_get(cmp, what = "global")
  expect_identical(names(global), c("statistic", "p_value", "n_comparable",
                                    "n_rules", "n_perm_used"))
  expect_identical(global$p_value, cmp$global$p_value)
  expect_identical(global$statistic, cmp$global$statistic)
  expect_error(hg_get(cmp, what = "nodes"), class = "hypergraphs_bad_input")
})

test_that("hg_compare is calibrated under the null", {
  skip_on_cran()
  rejections <- vapply(1:10, function(s) {
    set.seed(2000 + s)
    gen <- function() replicate(8, sample(c("a", "b", "c"), 15,
                                          replace = TRUE),
                                simplify = FALSE)
    cmp <- hg_compare(.pair(gen(), gen(), 2), n_perm = 99, seed = s)
    cmp$global$p_value < 0.05
  }, logical(1L))
  # nominal 5% level: 10 null runs should almost never reject 4+ times
  expect_lte(sum(rejections), 3L)
})

test_that("permutation p-values are valid (add-one) and BH-adjusted", {
  x <- replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE)
  y <- replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE)
  cmp <- hg_compare(.pair(x, y, 2), n_perm = 49, seed = 7)
  df <- hg_get(cmp)
  expect_true(all(df$p_value > 0 & df$p_value <= 1, na.rm = TRUE))
  expect_true(all(df$p_adj >= df$p_value, na.rm = TRUE))
  # identical cohorts: no differences at all
  expect_true(all(abs(df$diff) < 1e-12, na.rm = TRUE))
  expect_false(any(df$significant))
})

test_that("methods: print, summary, plot, accessor filters", {
  skip_on_cran()
  bs <- hg_bootstrap(.hi_planted(), n_boot = 50, max_order = 3, seed = 5)
  expect_invisible(print(bs))
  expect_output(print(bs), "Memory-network bootstrap")
  s <- summary(bs)
  expect_s3_class(s, "hypergraphs_summary")
  expect_identical(s$edges, hg_get(bs))
  expect_identical(names(s$by_order), c("order", "n_edges", "mean_support",
                                        "min_support", "mean_ci_width"))
  high_support <- hg_get(bs, min_support = 0.95)
  expect_true(all(high_support$support >= 0.95))
  grDevices::pdf(NULL)
  p <- plot(bs, top = 5)
  expect_s3_class(p, "ggplot")
  x <- replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE)
  y <- replicate(6, rep(c("a", "b", "d"), 4), simplify = FALSE)
  cmp <- hg_compare(.pair(x, y, 2), n_perm = 49, seed = 6)
  expect_invisible(print(cmp))
  expect_output(print(cmp), "Memory-network comparison")
  cmp_summary <- summary(cmp)
  expect_s3_class(cmp_summary$by_order, "data.frame")
  expect_named(cmp_summary$overall, c("statistic", "p_value", "n_permutations"))
  p2 <- plot(cmp, top = 5)
  expect_s3_class(p2, "ggplot")
  grDevices::dev.off()
})

test_that("error paths: invalid arguments", {
  seqs <- .hi_det_seqs(4L)
  expect_error(hg_bootstrap(seqs, n_boot = 1), "n_boot")
  expect_error(hg_bootstrap(seqs, level = 1.5), "level")
  expect_error(hg_bootstrap(list(c("a", "b"))), "at least 2 sequences")
  expect_error(hg_bootstrap(seqs, actor = "id"), "actor")
  expect_error(hg_compare(.pair(seqs, list(c("a", "b")), 2)),
               "at least 2 sequences")
  expect_error(hg_compare(.pair(seqs, seqs, 2), groups = c("x", "x")),
               class = "hypergraphs_bad_input")
  expect_error(hg_compare(.pair(seqs, seqs, 2), n_perm = 1), "n_perm")
  expect_error(hg_compare(seqs), class = "hypergraphs_bad_input")
  expect_error(
    hg_bootstrap(data.frame(a = "x"), action = "missing"), "action")
})

test_that("accessor sort_by orders deterministically", {
  bs <- hg_bootstrap(.hi_planted(), n_boot = 30, max_order = 3, seed = 8)
  df <- hg_get(bs, sort_by = "count")
  expect_true(all(diff(df$count) <= 0))
  x <- replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE)
  y <- replicate(6, rep(c("a", "b", "d"), 4), simplify = FALSE)
  cmp <- hg_compare(.pair(x, y, 2), n_perm = 49, seed = 6)
  dfc <- hg_get(cmp, sort_by = "abs_diff")
  d_sorted <- abs(dfc$diff)
  d_sorted <- d_sorted[!is.na(d_sorted)]  # NA diffs sort last by order()
  expect_true(all(diff(d_sorted) <= 1e-12))
  expect_error(hg_get(bs, sort_by = "nope"), "arg")
})


test_that("hon(group =) builds one network per group; hg_compare reads it", {
  skip_on_cran()
  x <- replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE)
  y <- replicate(6, rep(c("a", "b", "d"), 4), simplify = FALSE)
  z <- replicate(6, rep(c("c", "b", "a"), 4), simplify = FALSE)
  model <- hon(c(x, y, z), group = rep(c("x", "y", "z"), each = 6),
               max_order = 2)
  expect_s3_class(model, "hypergraphs_memory_group")
  expect_identical(names(model), c("x", "y", "z"))
  expect_identical(model[["y"]], hon(y, max_order = 2))
  stacked <- hg_get(model)
  expect_identical(unique(stacked$group), c("x", "y", "z"))
  expect_output(print(model), "3 groups")
  # three groups need an explicit pair; the pair equals the engine
  expect_error(hg_compare(model, n_perm = 9), class = "hypergraphs_bad_input")
  cmp <- hg_compare(model, groups = c("x", "z"), n_perm = 19, seed = 3)
  ref <- .hg_compare_pair(x, z, n_perm = 19, max_order = 2, min_freq = 1,
                          names = c("x", "z"), seed = 3)
  expect_identical(cmp, ref)
  # long data with a group column
  long <- data.frame(id = rep(paste0("s", 1:12), each = 12),
                     t = rep(1:12, 12), code = unlist(c(x, y)),
                     period = rep(c("early", "late"), each = 72))
  by_period <- hon(long, actor = "id", action = "code", time = "t",
                   group = "period", max_order = 2)
  expect_identical(names(by_period), c("early", "late"))
  expect_identical(by_period[["late"]]$matrix, hon(y, max_order = 2)$matrix)
  # bootstrap per group
  bg <- hg_bootstrap(by_period, n_boot = 10, seed = 2)
  expect_s3_class(bg, "hypergraphs_bootstrap_group")
  expect_identical(unique(summary(bg)$edges$group), c("early", "late"))
  expect_error(hon(long, actor = "id", action = "code", time = "t",
                   group = c("a", "b")), class = "hypergraphs_bad_input")
})

# ---- Missing states are gaps (M01) ----------------------------------------

test_that("hg_bootstrap() counts no transition across a gap", {
  gap <- list(c(NA, "a", "b", NA, NA, "c", "d", "a"),
              c("b", "c", NA, "d", "a", "b", NA))
  runs <- list(c("a", "b"), c("c", "d", "a"), c("b", "c"),
               c("d", "a", "b"))
  bs <- hg_bootstrap(gap, n_boot = 5L, max_order = 2L, seed = 1L)
  tab <- hg_get(bs)
  expect_false(anyNA(c(tab$from, tab$to)))
  expect_false(any(c(tab$from, tab$to) == "NA"))
  # the observed rules are those of the runs
  ref <- hg_get(hon(runs, max_order = 2L, method = "hon"))
  expect_identical(tab[c("from", "to", "count", "probability")],
                   ref[c("from", "to", "count", "probability")])
  # the resampling unit is the original sequence, not the run
  expect_identical(bs$n_trajectories, 2L)
  expect_identical(.hi_parse(gap), list(runs[1:2], runs[3:4]))
})

test_that("hg_bootstrap() keeps a real state spelled \"NA\"", {
  tab <- hg_get(hg_bootstrap(list(c("a", "NA", "b"), c("a", "NA", "b")),
                             n_boot = 3L, max_order = 1L, seed = 1L))
  expect_false(anyNA(c(tab$from, tab$to)))
  expect_setequal(paste(tab$from, tab$to), c("a NA", "NA b"))
})

test_that("hg_bootstrap() collapses repeats within runs only", {
  seqs <- list(c("a", "a", NA, "a", "b", "b"), c("a", "b", NA, "b", "b", "a"))
  tab <- hg_get(hg_bootstrap(seqs, n_boot = 3L, max_order = 1L,
                             collapse_repeats = TRUE, seed = 1L))
  expect_identical(paste(tab$from, tab$to), c("a b", "b a"))
  expect_identical(tab$count, c(2L, 1L))
})

test_that("hg_compare() counts no transition across a gap", {
  seqs <- list(c("a", "b", NA, "c", "a"), c("a", "b", "a", NA, "b"),
               c("c", NA, "a", "b", "c"), c("b", "c", NA, NA, "a"))
  g <- hon(seqs, group = c("x", "x", "y", "y"), max_order = 1L)
  cmp <- hg_compare(g, n_perm = 9L, seed = 1L)
  tab <- hg_get(cmp)
  expect_false(anyNA(c(tab$from, tab$to)))
  expect_false(any(c(tab$from, tab$to) == "NA"))
})

# ---- No rule survives min_freq (M05) ---------------------------------------

test_that("inference with no rule above min_freq raises a classed error", {
  seqs <- rep(list(c("a", "b")), 2L)
  expect_error(hg_bootstrap(seqs, n_boot = 3L, min_freq = 100L,
                            max_order = 1L),
               class = "hypergraphs_empty_result")
  g <- hon(rep(list(c("a", "b"), c("b", "a")), 2L),
           group = c("x", "y", "x", "y"), max_order = 1L, min_freq = 100L)
  expect_error(hg_compare(g, n_perm = 3L), class = "hypergraphs_empty_result")
  # the rule table of an empty extraction keeps its columns
  empty <- .hi_rule_table(list(rules = new.env(), count = new.env()))
  expect_identical(nrow(empty), 0L)
  expect_identical(names(empty), c("source_key", "from", "to", "order",
                                   "count", "probability"))
})

test_that("hg_bootstrap() survives replicates whose extraction is empty", {
  # one sequence carries the only frequent transition; a replicate that
  # never draws it often extracts no rule at all
  seqs <- list(rep(c("a", "b"), 3L), c("c", "d"), c("e", "f"), c("g", "h"))
  bs <- hg_bootstrap(seqs, n_boot = 30L, min_freq = 3L, max_order = 1L,
                     seed = 1L)
  tab <- hg_get(bs)
  expect_true(nrow(tab) > 0L)
  expect_true(all(tab$support < 1))
  expect_s3_class(summary(bs), "hypergraphs_summary")
})

# ---- Comparisons without a comparable rule (M06) ---------------------------

test_that("hg_compare() reports no global test when the groups share nothing", {
  g <- hon(list(c("a", "b", "a"), c("a", "b", "a"),
                c("c", "d", "c"), c("c", "d", "c")),
           group = c("x", "x", "y", "y"), max_order = 1L)
  expect_warning(cmp <- hg_compare(g, n_perm = 3L, seed = 1L),
                 class = "hypergraphs_undefined_statistic")
  expect_true(is.na(cmp$global$statistic))
  expect_true(is.na(cmp$global$p_value))
  expect_identical(cmp$global$n_comparable, 0L)
  expect_true(all(is.na(hg_get(cmp)$diff)))
  expect_true(is.na(summary(cmp)$by_order$max_abs_diff))
})

test_that("hg_compare() averages over the comparable rules only", {
  # a -> b and b -> a are seen in both groups; c -> d only in y
  seqs <- list(c("a", "b", "a"), c("a", "b", "b"),
               c("a", "b", "a", "c", "d"), c("a", "a", "b", "c", "d"))
  g <- hon(seqs, group = c("x", "x", "y", "y"), max_order = 1L)
  cmp <- hg_compare(g, n_perm = 19L, seed = 1L)
  tab <- cmp$edges
  comparable <- !is.na(tab$diff)
  expect_true(any(!comparable))
  expect_identical(cmp$global$n_comparable, sum(comparable))
  expect_identical(cmp$global$n_rules, nrow(tab))
  w <- tab$count[comparable] / sum(tab$count[comparable])
  expect_equal(cmp$global$statistic, sum(w * abs(tab$diff[comparable])))
  expect_true(cmp$global$n_perm_used <= 19L)
})

# ---- Grouped wide-matrix input (M08) ---------------------------------------

test_that("hon(group =) reads a character matrix one sequence per row", {
  rows <- list(c("a", "b", "a", "b"), c("a", "b", "a", "b"),
               c("c", "d", "c", "d"), c("c", "d", "c", "d"))
  m <- do.call(rbind, rows)
  labels <- c("x", "x", "y", "y")
  from_matrix <- hon(m, group = labels, max_order = 1L)
  from_frame <- hon(as.data.frame(m, stringsAsFactors = FALSE),
                    group = labels, max_order = 1L)
  from_list <- hon(rows, group = labels, max_order = 1L)
  expect_identical(from_matrix, from_frame)
  expect_identical(hg_get(from_matrix), hg_get(from_list))
  expect_identical(
    hg_get(hg_bootstrap(from_matrix, n_boot = 5L, seed = 1L)),
    hg_get(hg_bootstrap(from_list, n_boot = 5L, seed = 1L)))
  expect_error(hon(m, group = rep(c("x", "y"), 4L), max_order = 1L),
               class = "hypergraphs_bad_input")
})

# ---- Count controls (M13) --------------------------------------------------

test_that("inference refuses fractional, vector and missing counts", {
  seqs <- .hi_det_seqs()
  bad <- list(list(n_boot = 2.5), list(n_boot = NA), list(max_order = 1.5),
              list(max_order = c(1, 2)), list(min_freq = c(1, 2)),
              list(min_freq = Inf))
  invisible(lapply(bad, \(arg) {
    expect_error(do.call(hg_bootstrap, c(list(seqs, seed = 1L), arg)),
                 class = "hypergraphs_bad_input")
  }))
  g <- hon(c(seqs, rev(seqs)), group = rep(c("x", "y"), each = 6L),
           max_order = 1L)
  expect_error(hg_compare(g, n_perm = 9.5), class = "hypergraphs_bad_input")
  expect_error(hg_compare(g, n_perm = 1L), class = "hypergraphs_bad_input")
})

test_that("sequences with no transition raise a classed error", {
  expect_error(hg_bootstrap(list("a", "b")), class = "hypergraphs_bad_input")
  expect_error(hon(list("a", "b")), class = "hypergraphs_bad_input")
  expect_error(hon(list(c("a", NA, "b"))), class = "hypergraphs_bad_input")
})

test_that("too few sequences raise a classed error", {
  seqs <- .hi_det_seqs(4L)
  expect_error(hg_bootstrap(list(c("a", "b"))),
               class = "hypergraphs_bad_input")
  expect_error(hg_compare(.pair(seqs, list(c("a", "b")), 2)),
               class = "hypergraphs_bad_input")
})

test_that("a model without its sequence data is refused, classed", {
  skip_on_cran()
  fit <- hon(ring_sequences)
  fit$data <- NULL
  expect_error(hg_bootstrap(fit, n_boot = 5), class = "hypergraphs_bad_input")
  expect_error(hg_compare(fit, hon(ring_sequences), n_perm = 5),
               class = "hypergraphs_bad_input")
})

test_that("inference validates `seed` and restores the caller's stream", {
  seqs <- .hi_planted(4L)
  expect_error(hg_bootstrap(seqs, n_boot = 5, seed = "a"),
               class = "hypergraphs_bad_input")
  expect_error(hg_bootstrap(seqs, n_boot = 5, seed = 1.5),
               class = "hypergraphs_bad_input")
  expect_error(hg_bootstrap(seqs, n_boot = 5, seed = c(1, 2)),
               class = "hypergraphs_bad_input")
  grouped <- .pair(.hi_planted(3L), .hi_planted(3L), 2)
  expect_error(hg_compare(grouped, n_perm = 5, seed = NA),
               class = "hypergraphs_bad_input")
  set.seed(42)
  before <- .Random.seed
  a <- hg_bootstrap(seqs, n_boot = 20, max_order = 2, seed = 3)
  expect_identical(.Random.seed, before)
  b <- hg_bootstrap(seqs, n_boot = 20, max_order = 2, seed = 3)
  expect_identical(a, b)
  hg_compare(grouped, n_perm = 9, seed = 3)
  expect_identical(.Random.seed, before)
})

test_that("a group bootstrap refuses estimation arguments it would ignore", {
  grouped <- .pair(.hi_planted(3L), .hi_planted(3L), 2)
  expect_error(hg_bootstrap(grouped, n_boot = 5, max_order = 1),
               class = "hypergraphs_bad_input")
  expect_error(hg_bootstrap(grouped, n_boot = 5, min_freq = 2),
               class = "hypergraphs_bad_input")
  expect_error(hg_bootstrap(grouped, n_boot = 5, action = "a"),
               class = "hypergraphs_bad_input")
  # resampling settings are still the caller's, and each group equals the
  # ungrouped bootstrap of its own data
  bg <- hg_bootstrap(grouped, n_boot = 10, seed = 2)
  expect_s3_class(bg, "hypergraphs_bootstrap_group")
  expect_identical(
    bg$x, hg_bootstrap(.hi_planted(3L), n_boot = 10, max_order = 2, seed = 2))
})

test_that("first-order support is below 1 only when replicates miss the context", {
  seqs <- c(replicate(5, c("a", "b", "c", "a", "b", "c"), simplify = FALSE),
            replicate(5, c("x", "b", "d", "x", "b", "d"), simplify = FALSE))
  df <- hg_get(hg_bootstrap(seqs, n_boot = 200, max_order = 2, seed = 1))
  first <- subset(df, order == 1L)
  # the support of a first-order context is the share of replicates that
  # observe it, which is also its n_boot_used share
  expect_equal(first$support, first$n_boot_used / 200)
  # the certain rules keep a degenerate interval at 1
  certain <- subset(df, order == 2L)
  expect_equal(certain$ci_lower, c(1, 1))
  expect_equal(certain$ci_upper, c(1, 1))
})

test_that("hg_get() and plot() validate their arguments with classed errors", {
  bs <- hg_bootstrap(.hi_planted(4L), n_boot = 10, max_order = 2, seed = 1)
  expect_error(hg_get(bs, min_support = NA), class = "hypergraphs_bad_input")
  expect_error(hg_get(bs, min_support = 2), class = "hypergraphs_bad_input")
  expect_error(hg_get(bs, order_min = 1.5), class = "hypergraphs_bad_input")
  x <- replicate(6, rep(c("a", "b", "c"), 4), simplify = FALSE)
  y <- replicate(6, rep(c("a", "b", "d"), 4), simplify = FALSE)
  cmp <- hg_compare(.pair(x, y, 2), n_perm = 19, seed = 6)
  expect_error(hg_get(cmp, significant = NA), class = "hypergraphs_bad_input")
  expect_error(hg_get(cmp, significant = "yes"),
               class = "hypergraphs_bad_input")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_error(plot(bs, top = 0), class = "hypergraphs_bad_input")
  expect_error(plot(cmp, top = 0), class = "hypergraphs_bad_input")
  # groups that share no context leave nothing to plot
  disjoint <- .pair(replicate(3, c("a", "b", "a", "b"), simplify = FALSE),
                    replicate(3, c("c", "d", "c", "d"), simplify = FALSE), 2)
  expect_warning(hg_compare(disjoint, n_perm = 9, seed = 1),
                 class = "hypergraphs_undefined_statistic")
  # the warning is asserted above; here only the result is needed
  none <- withCallingHandlers(
    hg_compare(disjoint, n_perm = 9, seed = 1),
    hypergraphs_undefined_statistic = function(w) {
      invokeRestart("muffleWarning")
    })
  expect_error(plot(none), class = "hypergraphs_empty_result")
})
