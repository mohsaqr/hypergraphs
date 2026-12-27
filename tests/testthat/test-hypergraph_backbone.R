# hg_backbone(): the backbone of a hypergraph by minimum description length.
# The values are checked against the two-part code written out by hand and
# against the shortest description found by trying every backbone. The
# comparison with the authors' code is a local test.

.bb_hg <- function(members, ...) {
  long <- data.frame(
    node = unlist(members),
    hyperedge = rep(names(members), lengths(members)),
    stringsAsFactors = FALSE
  )
  hypergraph_membership(long, node = "node", hyperedge = "hyperedge", ...)
}

# The length in bits of a weight of at least 1 with prior mean `mean`, as
# the equations of the paper give it. A weight of 1 takes no bits.
.bb_weight_bits <- function(weight, mean, prior) {
  bits <- if (identical(prior, "poisson")) {
    (mean - 1) / log(2) - (weight - 1) * log2(mean - 1) +
      log2(factorial(weight - 1))
  } else {
    log2(mean) + (weight - 1) * log2(mean / (mean - 1))
  }
  ifelse(weight == 1, 0, bits)
}

# The bits of every row of a roles table, from the two-part code: a parent
# alone, a child from its parent.
.bb_bits <- function(roles, n, prior = "geometric", gamma = 1) {
  n_sizes <- length(unique(roles$size))
  mean_weight <- mean(roles$weight)
  parent_mean <- 1 + 2 * (mean_weight - 1) / (1 + gamma)
  child_mean <- 1 + 2 * gamma * (mean_weight - 1) / (1 + gamma)
  alone <- log2(n_sizes) + log2(choose(n, roles$size)) +
    .bb_weight_bits(roles$weight, parent_mean, prior)
  parent_size <- roles$size[match(roles$parent, roles$hyperedge)]
  from_parent <- log2(n_sizes) + log2(pmin(parent_size, roles$size)) +
    log2(choose(parent_size, roles$overlap)) +
    log2(choose(n - parent_size, roles$size - roles$overlap)) +
    .bb_weight_bits(roles$weight, child_mean, prior)
  list(alone = alone,
       bits = ifelse(roles$role == "parent", alone, from_parent))
}

# The shortest description over every backbone, each child described from
# its cheapest parent.
.bb_shortest <- function(members, n, weight, prior, gamma) {
  m <- length(members)
  size <- lengths(members)
  n_sizes <- length(unique(size))
  mean_weight <- mean(weight)
  parent_mean <- 1 + 2 * (mean_weight - 1) / (1 + gamma)
  child_mean <- 1 + 2 * gamma * (mean_weight - 1) / (1 + gamma)
  alone <- log2(n_sizes) + log2(choose(n, size)) +
    .bb_weight_bits(weight, parent_mean, prior)
  overlap <- vapply(members, function(a) {
    vapply(members, function(b) length(intersect(a, b)), integer(1L))
  }, integer(m))
  # from_parent[c, p]
  from_parent <- log2(n_sizes) + log2(outer(size, size, pmin)) +
    log2(choose(matrix(size, m, m, byrow = TRUE), overlap)) +
    log2(choose(n - matrix(size, m, m, byrow = TRUE), size - overlap)) +
    .bb_weight_bits(weight, child_mean, prior)
  from_parent[overlap == 0L | diag(m) == 1] <- Inf
  lengths_of <- vapply(seq_len(2^m - 1L), function(mask) {
    in_backbone <- bitwAnd(mask, 2^(seq_len(m) - 1L)) > 0
    children <- which(!in_backbone)
    sum(alone[in_backbone]) +
      sum(vapply(children, function(child) {
        min(from_parent[child, in_backbone])
      }, numeric(1L)))
  }, numeric(1L))
  min(lengths_of)
}

.bb_random_members <- function(seed, n, m, max_size) {
  set.seed(seed)
  members <- unique(lapply(seq_len(m), function(k) {
    sort(sample(n, sample(seq_len(max_size), 1L)))
  }))
  used <- sort(unique(unlist(members)))
  members <- lapply(members, function(nodes) sprintf("n%02d", match(nodes, used)))
  stats::setNames(members, sprintf("e%02d", seq_along(members)))
}

test_that("a nested hyperedge is described from the hyperedge that holds it", {
  hg <- .bb_hg(list(big = c("a", "b", "c"), small = c("a", "b"),
                    apart = c("d", "e")))
  backbone <- hg_backbone(hg)
  expect_s3_class(backbone, c("net_hg_backbone", "net_hg"), exact = TRUE)
  expect_identical(hg_get(backbone)$hyperedge, c("apart", "big"))

  # five nodes and two sizes: a hyperedge alone takes 1 + log2 C(5, size)
  # bits, and `small` from `big` takes 1 + log2(2) + log2 C(3, 2) + log2 C(2, 0)
  alone <- 1 + log2(10)
  nested <- 1 + 1 + log2(3)
  roles <- hg_get(backbone, what = "roles")
  expect_identical(roles$hyperedge, c("apart", "big", "small"))
  expect_identical(roles$size, c(2L, 3L, 2L))
  expect_identical(roles$role, c("parent", "parent", "child"))
  expect_identical(roles$parent, c(NA, NA, "big"))
  expect_identical(roles$overlap, c(NA, NA, 2L))
  expect_equal(roles$bits, c(alone, alone, nested), tolerance = 1e-12)
  expect_equal(roles$saved, c(0, 0, alone - nested), tolerance = 1e-12)
  expect_identical(roles$weight, c(1, 1, 1))

  totals <- hg_get(backbone, what = "summary")
  expect_identical(totals$n_hyperedges, 3L)
  expect_identical(totals$n_backbone, 2L)
  expect_equal(totals$length, 2 * alone + nested, tolerance = 1e-12)
  expect_equal(totals$baseline, 3 * alone, tolerance = 1e-12)
  expect_equal(totals$compression, (2 * alone + nested) / (3 * alone),
               tolerance = 1e-12)
})

test_that("of two hyperedges of one size the later member list is the parent", {
  # `first` and `second` share three of four nodes; nine nodes, two sizes
  hg <- .bb_hg(list(first = c("a", "b", "c", "d"),
                    second = c("a", "b", "c", "x"),
                    pair1 = c("e", "f"), pair2 = c("g", "h")))
  backbone <- hg_backbone(hg)
  roles <- hg_get(backbone, what = "roles")
  expect_identical(roles$parent, c("second", NA, NA, NA))
  expect_equal(roles$bits[1L],
               1 + log2(4) + log2(choose(4, 3)) + log2(choose(5, 1)),
               tolerance = 1e-12)
  # node d belongs to the child only
  expect_false("d" %in% hg_get(backbone, what = "nodes")$node)
  expect_identical(backbone$n_nodes, 8L)
  kept <- hg_backbone(hg, drop_isolated = FALSE)
  expect_identical(kept$n_nodes, 9L)
  expect_identical(hg_get(kept, what = "roles"), roles)
})

test_that("the lengths are those of the two-part code and no shorter than the shortest", {
  skip_on_cran()
  for (seed in 1:40) {
    members <- .bb_random_members(seed, n = 8L, m = 9L, max_size = 4L)
    n <- length(unique(unlist(members)))
    weighted <- seed > 20L
    prior <- if (seed %% 2L) "geometric" else "poisson"
    gamma <- c(0.1, 0.5, 1)[seed %% 3L + 1L]
    weight <- if (weighted) {
      set.seed(seed + 1000L)
      1 + stats::rgeom(length(members), 0.5)
    }
    backbone <- hg_backbone(.bb_hg(members), edge_weights = weight,
                            prior = prior, gamma = gamma)
    roles <- hg_get(backbone, what = "roles")
    totals <- hg_get(backbone, what = "summary")
    by_hand <- .bb_bits(roles, n, prior, gamma)
    expect_equal(roles$bits, by_hand$bits, tolerance = 1e-10)
    expect_equal(roles$saved, by_hand$alone - by_hand$bits, tolerance = 1e-10)
    expect_equal(totals$length, sum(by_hand$bits), tolerance = 1e-10)
    expect_equal(totals$baseline, sum(by_hand$alone), tolerance = 1e-10)

    # a valid backbone: a parent is never a child, a child overlaps its parent
    children <- roles[roles$role == "child", ]
    expect_true(all(roles$role[match(children$parent, roles$hyperedge)] ==
                      "parent"))
    expect_true(all(children$overlap >= 1L))
    expect_true(all(children$saved > 0))

    shortest <- .bb_shortest(members, n, weight %||% rep(1, length(members)),
                             prior, gamma)
    expect_gte(totals$length, shortest - 1e-9)
    expect_lte(totals$length, totals$baseline + 1e-9)
  }
})

test_that("the greedy description is close to the shortest one", {
  skip_on_cran()
  found <- vapply(1:60, function(seed) {
    members <- .bb_random_members(seed, n = 8L, m = 9L, max_size = 4L)
    n <- length(unique(unlist(members)))
    totals <- hg_get(hg_backbone(.bb_hg(members)), what = "summary")
    shortest <- .bb_shortest(members, n, rep(1, length(members)),
                             "geometric", 1)
    c(greedy = totals$length, shortest = shortest)
  }, numeric(2L))
  # observed on these 60 cases: the shortest in 38, 0.4% longer on average
  ratio <- found["greedy", ] / found["shortest", ]
  expect_gte(mean(abs(ratio - 1) < 1e-9), 0.5)
  expect_lt(mean(ratio), 1.01)
  expect_lt(max(ratio), 1.06)
})

test_that("the backbone does not depend on the order of the rows", {
  skip_on_cran()
  members <- .bb_random_members(7L, n = 25L, m = 40L, max_size = 5L)
  long <- data.frame(node = unlist(members),
                     hyperedge = rep(names(members), lengths(members)),
                     stringsAsFactors = FALSE)
  parents_of <- function(table) {
    hg <- hypergraph_membership(table, node = "node", hyperedge = "hyperedge")
    backbone <- hg_backbone(hg)
    roles <- hg_get(backbone, what = "roles")
    list(parent = stats::setNames(roles$parent, roles$hyperedge),
         length = hg_get(backbone, what = "summary")$length)
  }
  reference <- parents_of(long)
  set.seed(11L)
  shuffled <- parents_of(long[sample(nrow(long)), ])
  expect_identical(shuffled$parent[names(reference$parent)], reference$parent)
  expect_equal(shuffled$length, reference$length, tolerance = 1e-12)
})

test_that("hyperedges with the same members count once", {
  hg <- .bb_hg(list(m1 = c("Ana", "Ben", "Cai"), m2 = c("Ana", "Ben"),
                    m3 = c("Ana", "Ben"), m4 = c("Ana", "Ben"),
                    m5 = c("Cai", "Dee"), m6 = c("Dee", "Eli")))
  backbone <- hg_backbone(hg)
  roles <- hg_get(backbone, what = "roles")
  expect_identical(roles$hyperedge, c("m1", "m2", "m5", "m6"))
  expect_identical(roles$role, c("parent", "child", "parent", "parent"))
  expect_identical(hg_get(backbone, what = "summary")$n_hyperedges, 4L)
  expect_identical(hg_get(backbone)$multiplicity, c(1L, 1L, 1L))
})

test_that("a weight is described under the prior of its role", {
  hg <- .bb_hg(list(m1 = c("Ana", "Ben", "Cai"), m2 = c("Ana", "Ben"),
                    m3 = c("Ana", "Ben"), m4 = c("Ana", "Ben"),
                    m5 = c("Cai", "Dee"), m6 = c("Dee", "Eli")))
  # mean weight 6 / 4; the prior mean of a parent at gamma = 0.1
  parent_mean <- 1 + 2 * (1.5 - 1) / 1.1
  alone <- 1 + log2(10)

  geometric <- hg_backbone(hg, edge_weights = "count", gamma = 0.1)
  roles <- hg_get(geometric, what = "roles")
  expect_identical(roles$weight, c(1, 3, 1, 1))
  expect_identical(roles$role, rep("parent", 4L))
  expect_equal(roles$bits[2L],
               alone + log2(parent_mean) +
                 2 * log2(parent_mean / (parent_mean - 1)),
               tolerance = 1e-12)
  # a weight of 1 adds nothing
  expect_equal(roles$bits[-2L], rep(alone, 3L), tolerance = 1e-12)

  poisson <- hg_backbone(hg, edge_weights = "count", prior = "poisson",
                         gamma = 0.1)
  expect_equal(hg_get(poisson, what = "roles")$bits[2L],
               alone + (parent_mean - 1) / log(2) -
                 2 * log2(parent_mean - 1) + log2(2),
               tolerance = 1e-12)

  # numeric weights are added over the copies of a hyperedge
  by_hand <- hg_backbone(hg, edge_weights = c(1, 1, 1, 1, 1, 1), gamma = 0.1)
  expect_identical(hg_get(by_hand, what = "roles"), roles)
  heavier <- hg_backbone(hg, edge_weights = c(1, 2, 2, 1, 1, 1), gamma = 0.1)
  expect_identical(hg_get(heavier, what = "roles")$weight, c(1, 5, 1, 1))
})

test_that("weights of 1 give the unweighted backbone", {
  members <- .bb_random_members(3L, n = 20L, m = 30L, max_size = 5L)
  hg <- .bb_hg(members)
  plain <- hg_backbone(hg)
  ones <- hg_backbone(hg, edge_weights = rep(1, hg$n_hyperedges), gamma = 0.2,
                      prior = "poisson")
  expect_identical(hg_get(ones, what = "roles"),
                   hg_get(plain, what = "roles"))
  expect_identical(hg_get(ones, what = "summary"),
                   hg_get(plain, what = "summary"))
  expect_identical(hg_get(ones), hg_get(plain))
})

test_that("a sparse incidence matrix gives the same backbone", {
  members <- .bb_random_members(5L, n = 20L, m = 30L, max_size = 5L)
  dense <- hg_backbone(.bb_hg(members))
  sparse <- hg_backbone(.bb_hg(members, sparse = TRUE))
  expect_identical(hg_get(sparse, what = "roles"),
                   hg_get(dense, what = "roles"))
  expect_identical(hg_get(sparse, what = "summary"),
                   hg_get(dense, what = "summary"))
})

test_that("the backbones of the bundled data keep their values", {
  skip_on_cran()
  tribunals <- hypergraph(icsid_tribunals, node = "arbitrator",
                          hyperedge = "case")
  totals <- hg_get(hg_backbone(tribunals), what = "summary")
  expect_identical(totals$n_hyperedges, 722L)
  expect_identical(totals$n_backbone, 137L)
  expect_equal(totals$length, 13156.9630655, tolerance = 1e-10)
  expect_equal(totals$baseline, 17154.0768337, tolerance = 1e-10)

  steps <- hypergraph(tutor_events, type = "membership", node = "event",
                      hyperedge = "step")
  totals <- hg_get(hg_backbone(steps), what = "summary")
  expect_identical(c(totals$n_hyperedges, totals$n_backbone), c(37L, 8L))
  expect_equal(totals$length, 317.317592449, tolerance = 1e-10)
  weighted <- hg_get(hg_backbone(steps, edge_weights = "count"),
                     what = "summary")
  expect_identical(weighted$n_backbone, 12L)
  expect_equal(weighted$length, 622.755324745, tolerance = 1e-10)
  expect_equal(weighted$baseline, 715.449260564, tolerance = 1e-10)
})

test_that("hg_get() reads the backbone and its two tables", {
  members <- .bb_random_members(9L, n = 20L, m = 30L, max_size = 5L)
  backbone <- hg_backbone(.bb_hg(members))
  roles <- hg_get(backbone, what = "roles")
  expect_named(roles, c("hyperedge", "size", "weight", "role", "parent",
                        "overlap", "bits", "saved"))
  expect_identical(class(roles), "data.frame")
  expect_identical(roles$hyperedge, names(members))

  # the default table is that of the backbone as a hypergraph
  plain <- backbone
  plain$backbone <- NULL
  class(plain) <- "net_hg"
  expect_identical(hg_get(backbone), hg_get(plain))
  expect_identical(hg_get(backbone, what = "nodes", sort_by = "degree"),
                   hg_get(plain, what = "nodes", sort_by = "degree"))
  expect_identical(hg_get(backbone)$hyperedge,
                   roles$hyperedge[roles$role == "parent"])

  children <- hg_get(backbone, what = "roles", role = "child")
  expect_identical(children$hyperedge, roles$hyperedge[roles$role == "child"])
  expect_identical(rownames(children), as.character(seq_len(nrow(children))))
  by_saving <- hg_get(backbone, what = "roles", sort_by = "saved", top = 3)
  expect_identical(nrow(by_saving), 3L)
  expect_identical(by_saving$saved,
                   sort(roles$saved, decreasing = TRUE)[1:3])

  expect_error(hg_get(backbone, what = "roles", role = "root"),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(backbone, what = "roles", sort_by = "hyperedge"),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(backbone, what = "roles", extra = 1),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(backbone, what = "summary", top = 1),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(backbone, what = "edges", role = "child"),
               class = "hypergraphs_bad_input")
  expect_error(hg_get(backbone, what = "parents"),
               class = "hypergraphs_bad_input")
})

test_that("the backbone prints its line and a subset of it is a hypergraph", {
  hg <- .bb_hg(list(big = c("a", "b", "c"), small = c("a", "b"),
                    apart = c("d", "e")))
  backbone <- hg_backbone(hg)
  printed <- capture.output(shown <- print(backbone))
  expect_identical(shown, backbone)
  expect_identical(
    printed[1L],
    "Backbone: 2 of 3 hyperedges, compression 0.94 (12.2 of 13.0 bits)")
  expect_match(printed[2L], "^Hypergraph: 5 nodes, 2 hyperedges")
  expect_true(all(nchar(printed) <= 80L))
  summarized <- capture.output(summary(backbone))
  expect_identical(summarized[1L], printed[1L])
  expect_identical(summarized[2L], "Hypergraph summary")

  weighted <- capture.output(print(
    hg_backbone(hg, edge_weights = c(4, 1, 1), prior = "poisson", gamma = 0.25)
  ))
  expect_match(paste(weighted[1:2], collapse = " "),
               "weights with a poisson prior, gamma = 0.25", fixed = TRUE)
  expect_true(all(nchar(weighted) <= 80L))

  part <- hg_subset(backbone, edges = "big")
  expect_identical(class(part), "net_hg")
  expect_null(part$backbone)
})

test_that("a hypergraph of one hyperedge has no compression", {
  hg <- .bb_hg(list(only = c("a", "b", "c")))
  expect_warning(backbone <- hg_backbone(hg),
                 class = "hypergraphs_undefined_statistic")
  totals <- hg_get(backbone, what = "summary")
  expect_identical(totals$n_backbone, 1L)
  expect_identical(totals$baseline, 0)
  expect_true(is.na(totals$compression))
  expect_output(print(backbone), "compression NA")
})

test_that("hyperedges that share no node are all in the backbone", {
  hg <- .bb_hg(list(e1 = c("a", "b"), e2 = c("c", "d"), e3 = c("e", "f", "g")))
  backbone <- hg_backbone(hg)
  expect_identical(hg_get(backbone, what = "roles")$role, rep("parent", 3L))
  expect_identical(hg_get(backbone, what = "summary")$compression, 1)
})

test_that("invalid arguments are refused", {
  hg <- .bb_hg(list(big = c("a", "b", "c"), small = c("a", "b"),
                    apart = c("d", "e")))
  bad <- function(...) {
    expect_error(hg_backbone(...), class = "hypergraphs_bad_input")
  }
  bad(list())
  bad(hg, gamma = 0)
  bad(hg, gamma = 1.5)
  bad(hg, gamma = "0.5")
  bad(hg, gamma = c(0.2, 0.4))
  bad(hg, prior = "powerlaw")
  bad(hg, prior = 1)
  bad(hg, edge_weights = c(1, 2))
  bad(hg, edge_weights = c(1, 2, 0))
  bad(hg, edge_weights = c(1, 2, 1.5))
  bad(hg, edge_weights = c(1, 2, NA))
  bad(hg, edge_weights = "idf")
  bad(hg, drop_isolated = NA)

  empty <- hg_subset(hg, edges = "apart")
  empty$incidence[] <- 0
  empty$hyperedges <- list(character(0))
  bad(empty)
})
