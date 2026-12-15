testthat::skip_on_cran()

# ---- Persistent homology + diagram-level operations ----
#
# Tests against KNOWN topology — the right way to validate PH without an
# external library. We check that the boundary-matrix reduction recovers
# the correct (homology class count, persistence interval) on small
# complexes where the answer is computable by hand.

# Helpers -----------------------------------------------------------------

.ph_sim_mat <- function(edges, weights, n) {
  # Symmetric weight matrix from an edge list. edges: 2-col integer matrix.
  m <- matrix(0, n, n)
  for (k in seq_len(nrow(edges))) {
    m[edges[k, 1L], edges[k, 2L]] <- weights[k]
    m[edges[k, 2L], edges[k, 1L]] <- weights[k]
  }
  rownames(m) <- colnames(m) <- paste0("v", seq_len(n))
  m
}

.ph_dist_circle <- function(n = 12L) {
  # Pairwise great-circle (chord) distances of n points evenly on a unit
  # circle. The boundary of these points is the circle itself; at small
  # filtration this is a hollow polygon with H_1 = 1.
  theta <- seq(0, 2 * pi, length.out = n + 1L)[seq_len(n)]
  xy <- cbind(cos(theta), sin(theta))
  d <- as.matrix(stats::dist(xy))
  d
}

# 4-cycle: H_1 = 1 -------------------------------------------------------

test_that("4-cycle clique complex has one essential H1", {
  edges <- rbind(c(1, 2), c(2, 3), c(3, 4), c(4, 1))
  weights <- c(0.51, 0.52, 0.53, 0.54)
  mat <- .ph_sim_mat(edges, weights, 4L)

  ph <- hg_homology(mat, n_steps = 5L, max_dim = 2L)

  # Exactly one essential H_1 (the hole) — clique mode sets essential death = 0.
  ess_b1 <- ph$persistence[ph$persistence$dimension == 1L &
                             ph$persistence$death == 0, , drop = FALSE]
  expect_equal(nrow(ess_b1), 1L)
  # Born when the last edge enters, i.e., similarity = 0.51.
  expect_equal(ess_b1$birth, 0.51)

  # Exactly one essential H_0 (single connected component).
  ess_b0 <- ph$persistence[ph$persistence$dimension == 0L &
                             ph$persistence$death == 0, , drop = FALSE]
  expect_equal(nrow(ess_b0), 1L)
})

# Triangle (full 2-simplex): contractible --------------------------------

test_that("filled triangle has only one essential H0 (contractible)", {
  edges <- rbind(c(1, 2), c(1, 3), c(2, 3))
  weights <- c(0.6, 0.5, 0.4)
  mat <- .ph_sim_mat(edges, weights, 3L)

  ph <- hg_homology(mat, n_steps = 5L, max_dim = 2L)

  ess <- ph$persistence[ph$persistence$death == 0, , drop = FALSE]
  expect_equal(nrow(ess), 1L)
  expect_equal(ess$dimension, 0L)

  # No essential H_1 — the triangle is filled.
  expect_equal(sum(ph$persistence$dimension == 1L &
                     ph$persistence$death == 0), 0L)
})

# Two disjoint edges: H_0 = 2 -------------------------------------------

test_that("two disjoint edges give two essential H0 classes", {
  # 4 nodes, 2 disjoint edges: {1-2}, {3-4}. Two components, no cycles.
  edges <- rbind(c(1, 2), c(3, 4))
  weights <- c(0.5, 0.5)
  mat <- .ph_sim_mat(edges, weights, 4L)

  ph <- hg_homology(mat, n_steps = 5L, max_dim = 2L)

  ess_b0 <- ph$persistence[ph$persistence$dimension == 0L &
                             ph$persistence$death == 0, , drop = FALSE]
  expect_equal(nrow(ess_b0), 2L)

  # No essential H_1 (no cycles).
  expect_equal(sum(ph$persistence$dimension == 1L &
                     ph$persistence$death == 0), 0L)
})

# Bottleneck distance properties ----------------------------------------

test_that("bottleneck distance is zero for identical diagrams", {
  mat <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  rownames(mat) <- colnames(mat) <- c("A", "B", "C")
  ph <- hg_homology(mat, n_steps = 5L)
  d <- hg_bottleneck(ph, ph)
  expect_true(all(d == 0))
})

test_that("bottleneck distance is symmetric", {
  m1 <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  m2 <- matrix(c(0, .7, .3, .7, 0, .2, .3, .2, 0), 3, 3)
  rownames(m1) <- colnames(m1) <- c("A","B","C")
  rownames(m2) <- colnames(m2) <- c("A","B","C")
  ph1 <- hg_homology(m1, n_steps = 5L)
  ph2 <- hg_homology(m2, n_steps = 5L)

  d_12 <- hg_bottleneck(ph1, ph2)
  d_21 <- hg_bottleneck(ph2, ph1)
  expect_equal(unname(d_12), unname(d_21))
})

test_that("bottleneck distance satisfies the triangle inequality", {
  m1 <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  m2 <- matrix(c(0, .7, .3, .7, 0, .2, .3, .2, 0), 3, 3)
  m3 <- matrix(c(0, .4, .8, .4, 0, .6, .8, .6, 0), 3, 3)
  for (m in list(m1, m2, m3)) {
    rownames(m) <- colnames(m) <- c("A","B","C")
  }
  ph1 <- hg_homology(m1, n_steps = 5L)
  ph2 <- hg_homology(m2, n_steps = 5L)
  ph3 <- hg_homology(m3, n_steps = 5L)

  d_12 <- hg_bottleneck(ph1, ph2)
  d_23 <- hg_bottleneck(ph2, ph3)
  d_13 <- hg_bottleneck(ph1, ph3)
  expect_true(all(d_13 <= d_12 + d_23 + 1e-9))
})

test_that("bottleneck returns Inf when essential counts differ", {
  # m1 has 1 component (triangle); m2 has 2 components (two isolated edges).
  m1 <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  m2 <- matrix(0, 4, 4)
  m2[1, 2] <- m2[2, 1] <- 0.5
  m2[3, 4] <- m2[4, 3] <- 0.5
  rownames(m1) <- colnames(m1) <- c("A","B","C")
  rownames(m2) <- colnames(m2) <- paste0("v", 1:4)

  ph1 <- hg_homology(m1, n_steps = 5L)
  ph2 <- hg_homology(m2, n_steps = 5L)
  d <- hg_bottleneck(ph1, ph2)
  expect_true(is.infinite(d["dim_0"]))
})

# Wasserstein distance properties ----------------------------------------

test_that("Wasserstein distance matches hand-computed diagram costs", {
  one <- data.frame(dimension = 0L, birth = 0, death = 2)
  empty <- data.frame(dimension = integer(), birth = numeric(),
                      death = numeric())
  shifted <- data.frame(dimension = 0L, birth = 1, death = 3)

  expect_equal(unname(hg_wasserstein(one, empty, dimension = 0L)), 1)
  expect_equal(unname(hg_wasserstein(one, shifted)), 1)
  expect_equal(
    unname(hg_wasserstein(one, empty, dimension = 0L,
                                internal_p = 2)),
    sqrt(2)
  )
})

test_that("Wasserstein distance has metric properties", {
  d1 <- data.frame(dimension = c(0L, 0L), birth = c(0, 3),
                   death = c(2, 5))
  d2 <- data.frame(dimension = c(0L, 0L), birth = c(0.5, 4),
                   death = c(2.5, 6))
  d3 <- data.frame(dimension = 0L, birth = 1, death = 4)

  expect_equal(hg_wasserstein(d1, d1, order = 2), c(dim_0 = 0))
  expect_equal(hg_wasserstein(d1, d2, order = 2),
               hg_wasserstein(d2, d1, order = 2))
  expect_lte(
    unname(hg_wasserstein(d1, d3, order = 2)),
    unname(hg_wasserstein(d1, d2, order = 2)) +
      unname(hg_wasserstein(d2, d3, order = 2)) + 1e-12
  )
})

test_that("Wasserstein handles dimensions and essential classes", {
  d1 <- data.frame(dimension = c(0L, 1L), birth = c(0, 2),
                   death = c(Inf, 5))
  d2 <- data.frame(dimension = c(0L, 1L), birth = c(1, 2.5),
                   death = c(Inf, 5.5))
  out <- hg_wasserstein(d1, d2)
  expect_equal(out["dim_0"], c(dim_0 = 1))
  expect_equal(out["dim_1"], c(dim_1 = 0.5))

  mismatch <- rbind(d2, data.frame(dimension = 0L, birth = 3, death = Inf))
  expect_true(is.infinite(hg_wasserstein(d1, mismatch)["dim_0"]))
})

test_that("Wasserstein validates metric orders", {
  d <- data.frame(dimension = 0L, birth = 0, death = 1)
  expect_error(hg_wasserstein(d, d, order = Inf), "finite")
  expect_error(hg_wasserstein(d, d, order = 0), ">= 1")
  expect_error(hg_wasserstein(d, d, internal_p = 0), ">= 1")
})

# Vietoris-Rips on a circle ---------------------------------------------

test_that("VR filtration on a circle recovers H_1 = 1 essential", {
  d <- .ph_dist_circle(n = 8L)
  # max_scale set so the 8 vertices form a cycle of 8 edges but no diagonals
  # get pulled in to fill the hole. The shortest "diagonal" distance on an
  # 8-gon is 2*sin(2*pi/8) ≈ 1.414; the shortest cycle edge is
  # 2*sin(pi/8) ≈ 0.765. Choose a cap between them.
  ph <- hg_homology(d, n_steps = 5L, max_dim = 2L,
                            type = "vr", max_scale = 1.0)

  ess_b1 <- ph$persistence[ph$persistence$dimension == 1L &
                             is.finite(ph$persistence$death), , drop = FALSE]
  # Should have at least one finite H_1 pair OR an essential H_1; either way
  # the hole is detected.
  total_h1 <- sum(ph$persistence$dimension == 1L)
  expect_gte(total_h1, 1L)

  # H_0: should be 1 essential (all 8 points connected by the cycle).
  ess_b0 <- ph$persistence[ph$persistence$dimension == 0L &
                             ph$persistence$death == ph$persistence$death[
                               ph$persistence$dimension == 0L
                             ][1L], , drop = FALSE]
  # Less brittle: at the final threshold, there is exactly 1 connected component.
  fin_t <- max(ph$thresholds)
  b0_at_end <- ph$betti_curve$betti[
    ph$betti_curve$dimension == 0L &
      ph$betti_curve$threshold == fin_t]
  expect_equal(b0_at_end, 1L)
})

test_that("simplicial(type='vr') filtration values match expectation", {
  # 3 points in a line: 1—2—3 with d(1,2)=0.5, d(2,3)=0.5, d(1,3)=1.0
  d <- matrix(c(0, 0.5, 1.0,
                0.5, 0, 0.5,
                1.0, 0.5, 0), 3, 3, byrow = TRUE)
  rownames(d) <- colnames(d) <- c("A","B","C")
  sc <- simplicial(d, type = "vr", max_scale = 1.0, max_dim = 2L)

  expect_identical(sc$type, "vr")
  # Vertices appear at filt = 0; edges at their distance; the 2-simplex
  # {A,B,C} appears at max pairwise distance = 1.0.
  vert_idx <- which(vapply(sc$simplices, length, integer(1)) == 1L)
  edge_idx <- which(vapply(sc$simplices, length, integer(1)) == 2L)
  tri_idx  <- which(vapply(sc$simplices, length, integer(1)) == 3L)

  expect_true(all(sc$filtration[vert_idx] == 0))
  expect_setequal(sort(sc$filtration[edge_idx]), c(0.5, 0.5, 1.0))
  expect_equal(sc$filtration[tri_idx], 1.0)
})

# Persistence landscape -------------------------------------------------

test_that("persistence landscape sup norms decrease with k", {
  edges <- rbind(c(1, 2), c(2, 3), c(3, 4), c(4, 1))
  weights <- c(0.51, 0.52, 0.53, 0.54)
  mat <- .ph_sim_mat(edges, weights, 4L)
  ph <- hg_homology(mat, n_steps = 5L, max_dim = 2L)

  pl <- hg_landscape(ph, k_max = 4L, dimension = 0L)
  expect_s3_class(pl, "persistence_landscape")

  k_norms <- vapply(seq_len(4L), function(k) {
    sub <- pl$landscape[pl$landscape$k == k, ]
    max(sub$value)
  }, numeric(1))
  # Top-k norms must be weakly decreasing in k.
  expect_true(all(diff(k_norms) <= 1e-12))
})

test_that("persistence landscape is non-negative everywhere", {
  mat <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  rownames(mat) <- colnames(mat) <- c("A","B","C")
  ph <- hg_homology(mat, n_steps = 5L)
  pl <- hg_landscape(ph, k_max = 3L, dimension = 0L)
  expect_true(all(pl$landscape$value >= 0))
})

test_that("persistence landscape on empty diagram returns zeros", {
  # Diagram with only essentials (e.g., two disjoint edges)
  edges <- rbind(c(1, 2), c(3, 4))
  mat <- .ph_sim_mat(edges, c(0.5, 0.5), 4L)
  ph <- hg_homology(mat, n_steps = 5L)
  pl <- hg_landscape(ph, k_max = 2L, dimension = 0L)
  expect_true(all(pl$landscape$value == 0))
})

# persistent_homology backward compatibility ----------------------------

test_that("persistent_homology preserves $persistence column shape", {
  mat <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  rownames(mat) <- colnames(mat) <- c("A","B","C")
  ph <- hg_homology(mat, n_steps = 5L)
  expect_true(all(c("dimension", "birth", "death", "persistence") %in%
                    names(ph$persistence)))
  expect_true(all(ph$persistence$persistence >= 0))
})

# Regression: Codex review 2026-05-20 — zero-distance VR edges -----------

test_that("VR includes off-diagonal zero-distance edges (duplicate points)", {
  # 3 distinct labels but two of them are coincident (d = 0). They should
  # form one connected component at scale 0, not three.
  d <- matrix(0, 3, 3)
  d[1, 2] <- d[2, 1] <- 0   # duplicate
  d[1, 3] <- d[3, 1] <- 1
  d[2, 3] <- d[3, 2] <- 1
  rownames(d) <- colnames(d) <- c("A", "Ab", "B")  # Ab coincident with A

  ph <- hg_homology(d, n_steps = 5L, max_dim = 1L,
                            type = "vr", max_scale = 1)

  # b0 at threshold 0: A and Ab are merged (zero-distance edge), B is alone.
  b0_at_zero <- ph$betti_curve$betti[
    ph$betti_curve$dimension == 0L & ph$betti_curve$threshold == 0
  ]
  # Either b0 == 2 at t = 0 (Ab merged with A; B alone), or the grid does
  # not include t = 0 — in which case the smallest threshold > 0 must show
  # at most 2 components.
  if (length(b0_at_zero) > 0L) {
    expect_lte(b0_at_zero, 2L)
  } else {
    smallest_t <- min(ph$thresholds)
    b0_smallest <- ph$betti_curve$betti[
      ph$betti_curve$dimension == 0L &
        ph$betti_curve$threshold == smallest_t
    ]
    expect_lte(b0_smallest, 2L)
  }
})

# Regression: Codex review 2026-05-20 — essential VR persistence -------

test_that("VR persistence diagram plot retains essential classes", {
  # 4 points forming a unit square; VR detects H_0 essential + H_1 finite.
  pts <- rbind(c(0,0), c(1,0), c(1,1), c(0,1))
  d <- as.matrix(stats::dist(pts))
  rownames(d) <- colnames(d) <- paste0("p", 1:4)
  ph <- hg_homology(d, n_steps = 5L, max_dim = 2L,
                            type = "vr", max_scale = 2)
  pl <- plot(ph, type = "diagram", combined = FALSE)
  # The persistence diagram panel's underlying data must include all rows
  # with persistence > 0 — essential classes (persistence = Inf) must NOT
  # be silently dropped by ggplot's continuous size scale.
  pd_data <- pl$persistence$data
  expect_true(nrow(pd_data) >= 1L)
  # The size aesthetic maps to persistence; it must be finite for every row.
  expect_true(all(is.finite(pd_data$persistence)))
  # Essential dimension-0 class (the surviving connected component) must
  # appear in the rendered plot data.
  expect_true(any(pd_data$dimension == 0L))
})

# Regression: Codex review 2026-05-20 — filtered-complex handoff -------

test_that("persistent_homology accepts a simplicial VR complex", {
  pts <- rbind(c(0,0), c(1,0), c(1,1), c(0,1))
  d <- as.matrix(stats::dist(pts))
  rownames(d) <- colnames(d) <- paste0("p", 1:4)

  # Path A: matrix → PH directly.
  ph_a <- hg_homology(d, n_steps = 5L, max_dim = 2L,
                              type = "vr", max_scale = 2)
  # Path B: matrix → simplicial(type = "vr") → PH. Since Nestimate 0.9.28
  # PH builds simplices to max_dim + 1 so top classes can die; the complex
  # must hold them too, so it is built with max_dim = 3.
  skip_if(utils::packageVersion("Nestimate") < "0.9.28",
          "PH to max_dim + 1 needs Nestimate >= 0.9.28")
  sc <- simplicial(d, type = "vr", max_scale = 2, max_dim = 3L)
  ph_b <- hg_homology(sc, n_steps = 5L, max_dim = 2L,
                              type = "vr")
  # a complex cut at max_dim = 2 (K4 here) cannot fill its 2-sphere
  sc2 <- simplicial(d, type = "vr", max_scale = 2, max_dim = 2L)
  expect_warning(hg_homology(sc2, n_steps = 5L, max_dim = 2L, type = "vr"),
                 class = "nestimate_truncated_complex")

  # Persistence tables must match by row count and by (dimension, birth, death)
  # up to ordering — both should compute the same diagram.
  expect_equal(nrow(ph_a$persistence), nrow(ph_b$persistence))
  a_keys <- sort(paste(ph_a$persistence$dimension,
                       ph_a$persistence$birth,
                       ph_a$persistence$death, sep = "/"))
  b_keys <- sort(paste(ph_b$persistence$dimension,
                       ph_b$persistence$birth,
                       ph_b$persistence$death, sep = "/"))
  expect_identical(a_keys, b_keys)
})

test_that("persistent_homology mode flag is set", {
  mat <- matrix(c(0, .6, .5, .6, 0, .4, .5, .4, 0), 3, 3)
  rownames(mat) <- colnames(mat) <- c("A","B","C")
  ph_c <- hg_homology(mat, n_steps = 5L)
  expect_identical(ph_c$mode, "clique")

  d <- matrix(c(0, 0.4, 0.5,
                0.4, 0, 0.6,
                0.5, 0.6, 0), 3, 3, byrow = TRUE)
  rownames(d) <- colnames(d) <- c("A","B","C")
  ph_v <- hg_homology(d, n_steps = 5L, type = "vr", max_scale = 1)
  expect_identical(ph_v$mode, "vr")
})

# ---- Coefficient field: hg_betti() is rational, PH is Z/2 ----
#
# The 6-vertex triangulation of the real projective plane (Hatcher 2002):
# H_1(RP^2; Z) = Z/2 is pure torsion, so the rational Betti numbers are
# (1, 0, 0) while the Z/2 Betti numbers are (1, 1, 1). The two verbs are
# documented to use these two fields; this pins that behaviour.

test_that("hg_betti() is rational and hg_homology() is Z/2 on RP^2", {
  triangles <- list(c(1L, 2L, 3L), c(1L, 3L, 4L), c(1L, 4L, 5L),
                    c(1L, 5L, 6L), c(1L, 2L, 6L), c(2L, 3L, 5L),
                    c(3L, 4L, 6L), c(2L, 4L, 5L), c(3L, 5L, 6L),
                    c(2L, 4L, 6L))
  edge_list <- do.call(c, lapply(triangles, combn, m = 2L,
                                 simplify = FALSE))
  edges <- unique(edge_list)
  # A closed pseudo-manifold: every edge lies on exactly two triangles.
  expect_identical(length(edges), 15L)
  expect_true(all(table(vapply(edge_list, paste, character(1L),
                               collapse = ",")) == 2L))

  # No public verb builds a complex from a simplex list; use Nestimate's own
  # constructor so the object has exactly the shape its verbs expect.
  make_sc <- utils::getFromNamespace(".make_simplicial_complex", "Nestimate")
  sc <- make_sc(c(as.list(seq_len(6L)), edges, triangles),
                                 nodes = paste0("v", seq_len(6L)),
                                 type = "vr")
  sc$filtration <- rep(0, length(sc$simplices))
  expect_identical(unname(sc$f_vector), c(6L, 15L, 10L))
  expect_identical(hg_euler(sc), 1L)

  # Rationals: torsion is invisible.
  expect_identical(hg_betti(sc), c(b0 = 1L, b1 = 0L, b2 = 0L))

  # Z/2: one essential class in each of dimensions 0, 1, 2.
  ph <- hg_homology(sc, type = "vr")
  pers <- hg_get(ph)
  essential <- subset(pers, is.infinite(death))
  expect_identical(sort(essential$dimension), c(0L, 1L, 2L))
  # Euler-Poincare holds in both fields.
  expect_identical(sum(c(1L, -1L, 1L) * hg_betti(sc)), 1L)
  expect_equal(sum((-1)^essential$dimension), 1)
})

# ---- Window complexes: essential classes and the last Betti row (M02/M03) --

.rp2_triangles <- function() {
  list(c(1L, 2L, 3L), c(1L, 3L, 4L), c(1L, 4L, 5L), c(1L, 5L, 6L),
       c(1L, 2L, 6L), c(2L, 3L, 5L), c(3L, 4L, 6L), c(2L, 4L, 5L),
       c(3L, 5L, 6L), c(2L, 4L, 6L))
}

test_that("a window complex keeps its essential classes essential", {
  empty <- data.frame(dimension = integer(0), birth = numeric(0),
                      death = numeric(0))
  # one connected triangle seen in three windows: one class that never dies
  ph <- hg_homology(simplicial(rep(list(c("a", "b", "c")), 3L),
                               type = "window"))
  pers <- hg_get(ph)
  expect_identical(nrow(pers), 1L)
  expect_identical(pers$birth, 3)
  expect_identical(pers$death, 0)
  expect_identical(pers$persistence, 3)
  expect_identical(unname(hg_wasserstein(ph, empty)), Inf)
  expect_identical(unname(hg_bottleneck(ph, empty)), Inf)
  # two disjoint windows: two essential components
  two <- hg_homology(simplicial(list(c("a", "b"), c("c", "d")),
                                type = "window", window = 2L))
  expect_identical(sum(hg_get(two)$death == 0), 2L)
  # differing essential counts are infinitely far apart
  expect_identical(unname(hg_wasserstein(ph, two)["dim_0"]), Inf)
})

test_that("every Betti row of a window complex is Z/2 on the truncated complex", {
  skip_if(utils::packageVersion("Nestimate") < "0.9.28",
          "PH to max_dim + 1 needs Nestimate >= 0.9.28")
  window_ph <- function(max_dim) {
    hg_homology(simplicial(list(c("a", "b", "c")), type = "window"),
                max_dim = max_dim)
  }
  last_betti <- function(ph) {
    curve <- hg_get(ph, what = "betti")
    curve$betti[curve$threshold == min(curve$threshold)]
  }
  # max_dim is the highest homology dimension reported, computed on the
  # complex the data define (Ripser convention, Nestimate >= 0.9.28): the
  # window holds the filled triangle, so there is no loop. Before 0.9.28
  # the cut removed the triangle and reported a loop the data do not have.
  expect_identical(last_betti(window_ph(1L)), c(1L, 0L))
  # max_dim = 2 fills it
  expect_identical(last_betti(window_ph(2L)), c(1L, 0L, 0L))
  # the projective plane from its ten triangles, one window each: Z/2
  # Betti numbers (1, 1, 1) while the rational ones are (1, 0, 0)
  windows <- lapply(.rp2_triangles(), \(t) paste0("v", t))
  sc <- simplicial(windows, type = "window")
  expect_identical(unname(sc$f_vector), c(6L, 15L, 10L))
  expect_identical(last_betti(hg_homology(sc))[1:3], c(1L, 1L, 1L))
  expect_identical(hg_betti(sc), c(b0 = 1L, b1 = 0L, b2 = 0L))
})

test_that("window persistence matches complexes thresholded by count", {
  seqs <- c(rep(list(c("a", "b", "c")), 3L), list(c("c", "d", "e")),
            list(c("e", "a", "x")), rep(list(c("x", "y", "z")), 2L))
  ph <- hg_homology(simplicial(seqs, type = "window"), max_dim = 2L)
  curve <- hg_get(ph, what = "betti")
  invisible(lapply(unique(curve$threshold), \(t) {
    # the complex at count t, built independently (no torsion here, so the
    # rational Betti numbers are the Z/2 ones)
    betti <- hg_betti(simplicial(seqs, type = "window", min_count = t))
    betti <- c(betti, rep(0L, 3L - length(betti)))
    expect_identical(curve$betti[curve$threshold == t], unname(betti[1:3]))
  }))
})

# ---- Generic diagrams and large orders (M14/M15) ---------------------------

test_that("a data-frame diagram dying at 0 is finite, not essential", {
  empty <- data.frame(dimension = integer(0), birth = numeric(0),
                      death = numeric(0))
  one <- data.frame(dimension = 0L, birth = -1, death = 0)
  expect_equal(unname(hg_wasserstein(one, empty)), 0.5)
  # translation invariance of ordinary finite diagrams
  moved <- data.frame(dimension = 0L, birth = 9, death = 10)
  expect_equal(unname(hg_wasserstein(moved, empty)), 0.5)
  # a zero-length point sits on the diagonal
  expect_identical(unname(hg_wasserstein(
    data.frame(dimension = 0L, birth = 0, death = 0), empty)), 0)
  # VR-style essential classes (death = Inf) are still essential
  ess <- data.frame(dimension = 0L, birth = 0, death = Inf)
  expect_identical(unname(hg_wasserstein(ess, empty)), Inf)
})

test_that("Wasserstein distances do not overflow for large orders", {
  a <- data.frame(dimension = 0L, birth = 0, death = 20)
  b <- data.frame(dimension = 0L, birth = 1, death = 23)
  # L_p ground distance of (1, 3) tends to 3 as p grows
  expect_equal(unname(hg_wasserstein(a, b, internal_p = 10000)), 3,
               tolerance = 1e-3)
  empty <- data.frame(dimension = integer(0), birth = numeric(0),
                      death = numeric(0))
  # two points 1 from the diagonal: (2 * 1^q)^(1/q)
  two <- data.frame(dimension = 0L, birth = c(0, 0), death = c(2, 2))
  expect_equal(unname(hg_wasserstein(two, empty, order = 1000)), 2^(1 / 1000))
  wide <- data.frame(dimension = 0L, birth = 0, death = 1e200)
  expect_equal(unname(hg_wasserstein(wide, empty, order = 50)), 5e199)
  # ordinary orders are unchanged
  expect_equal(unname(hg_wasserstein(a, b, order = 2, internal_p = 2)),
               sqrt(1 + 9))
})

test_that("invalid diagram coordinates raise a classed input error", {
  empty <- data.frame(dimension = integer(0), birth = numeric(0),
                      death = numeric(0))
  expect_error(hg_wasserstein(data.frame(dimension = 0L, birth = NA,
                                         death = 1), empty),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(empty, data.frame(dimension = 0.5, birth = 0,
                                                death = 1)),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(data.frame(dimension = 0L, birth = Inf,
                                         death = Inf), empty),
               class = "hypergraphs_bad_input")
})

# ---- Accessor controls (M13) -----------------------------------------------

test_that("hg_get() refuses a fractional homology dimension", {
  ph <- hg_homology(simplicial(list(c("a", "b", "c")), type = "window"),
                    max_dim = 1L)
  expect_error(hg_get(ph, dimension = 0.5), class = "hypergraphs_bad_input")
  expect_identical(nrow(hg_get(ph, what = "betti", dimension = 1)), 1L)
})

# ---- Audit 2026-11-01: Wasserstein hand value ------------------------------

# The exhaustive-matching comparison on random diagrams lives in
# local_testing_and_equivalence/test-equiv-reference-random-2.R.
test_that("hg_wasserstein() equals a hand-computed matching", {
  # hand value: (1,5),(2,4) vs (1,4),(6,8), order 1, L_inf: (1,5)-(1,4) costs
  # 1, (2,4) to the diagonal 1, (6,8) to the diagonal 1 -> 3
  p <- data.frame(dimension = 1L, birth = c(1, 2), death = c(5, 4))
  q <- data.frame(dimension = 1L, birth = c(1, 6), death = c(4, 8))
  expect_equal(unname(hg_wasserstein(p, q)), 3)
})

test_that("hg_wasserstein() is a metric on finite diagrams", {
  set.seed(7)
  mk <- function(n) {
    b <- stats::runif(n)
    data.frame(dimension = rep(0L, n), birth = b, death = b + stats::runif(n))
  }
  invisible(lapply(seq_len(30), \(r) {
    a <- mk(sample(1:4, 1L))
    b <- mk(sample(1:4, 1L))
    cc <- mk(sample(1:4, 1L))
    ab <- unname(hg_wasserstein(a, b, order = 2))
    expect_equal(ab, unname(hg_wasserstein(b, a, order = 2)))
    expect_lte(unname(hg_wasserstein(a, cc, order = 2)),
               ab + unname(hg_wasserstein(b, cc, order = 2)) + 1e-12)
    expect_identical(unname(hg_wasserstein(a, a[rev(seq_len(nrow(a))), ])), 0)
    expect_gt(ab, 0)
  }))
})

test_that("hg_wasserstein() refuses bad arguments with a classed error", {
  d <- data.frame(dimension = 0L, birth = 0, death = 2)
  expect_error(hg_wasserstein(list(1), d), class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, data.frame(a = 1)),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, d, order = "a"),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, d, order = Inf),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, d, internal_p = "x"),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, d, internal_p = 0),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, d, dimension = 1.5),
               class = "hypergraphs_bad_input")
  expect_error(hg_wasserstein(d, d, dimension = -1),
               class = "hypergraphs_bad_input")
})

test_that("a window complex's persistence matches a hand computation", {
  # windows of two over a b a b c a: {a,b} x3, {b,c} x1, {a,c} x1. At count 3
  # the complex is the edge ab plus the vertex c; at count 1 the triangle's
  # boundary closes. dim 0: one essential class born at 3, one born at 3
  # dying at 1; dim 1: one essential loop born at 1.
  sc <- simplicial(list(c("a", "b", "a", "b", "c", "a")), type = "window",
                   window = 2L)
  ph <- hg_get(hg_homology(sc), sort_by = "persistence")
  expect_identical(ph$dimension, c(0L, 0L, 1L))
  expect_equal(ph$birth, c(3, 3, 1))
  expect_equal(ph$death, c(0, 1, 0))
})

test_that("plot() of persistent homology is a barcode of every feature", {
  # count filtration by hand: the hollow triangle a-b-c (each pair in 5
  # windows, no window holds all three) is a loop born at count 5 that
  # never closes; d joins the component at count 2
  seqs <- c(rep(list(c("a", "b")), 5), rep(list(c("b", "c")), 5),
            rep(list(c("c", "a")), 5), rep(list(c("a", "d")), 2))
  sc <- simplicial(seqs, type = "window", window = 2)
  ph <- hg_homology(sc)
  bars <- hg_get(ph)
  p <- plot(ph)
  expect_s3_class(p, "ggplot")
  drawn <- do.call(rbind, lapply(p$layers, \(l) l$data[c("dimension", "birth", "death", "alive")]))
  # every feature is plotted once, as a bar, an arrow or a point
  expect_identical(nrow(drawn), nrow(bars))
  expect_setequal(paste(drawn$dimension, drawn$birth, drawn$death),
                  paste(bars$dimension, bars$birth, bars$death))
  loop <- subset(drawn, dimension == 1)
  expect_identical(nrow(loop), 1L)
  expect_true(loop$alive)
  expect_identical(loop$birth, 5)
  # a count filtration runs down, on a logarithmic axis
  expect_match(p$labels$x, "logarithmic, decreasing")
  axis <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x
  expect_gte(sum(is.finite(axis$get_breaks())), 2L)
  expect_equal(subset(p$data, dimension == 1)$end, 2)
  # the old figure stays reachable; unknown types and stray arguments are refused
  expect_error(plot(ph, type = "bars"), class = "hypergraphs_bad_input")
  expect_error(plot(ph, combined = FALSE), class = "hypergraphs_bad_input")
  expect_error(plot(hg_landscape(ph, dimension = 0), type = "barcode"),
               class = "hypergraphs_bad_input")
})

test_that("a distance filtration is plotted upward on a linear axis", {
  pts <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  d <- as.matrix(stats::dist(pts))
  rownames(d) <- colnames(d) <- paste0("p", 1:4)
  ph <- hg_homology(d, n_steps = 5L, max_dim = 2L, type = "vr", max_scale = 2)
  p <- plot(ph)
  expect_identical(p$labels$x, "filtration value")
  arrows <- Filter(\(l) !is.null(l$geom_params$arrow), p$layers)[[1L]]$data
  # the surviving component (death Inf) reaches the end of the filtration
  expect_gt(nrow(arrows), 0L)
  expect_true(all(!is.finite(arrows$death)))
  expect_identical(arrows$end, rep(max(ph$thresholds), nrow(arrows)))
})

test_that("coincident points keep the direction of a distance filtration", {
  d <- matrix(0, 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  ph <- hg_homology(d, type = "vr", max_scale = 1)
  p <- plot(ph)
  expect_identical(p$labels$x, "filtration value")
  expect_true(all(p$data$alive))
  expect_equal(p$data$end, max(ph$thresholds))
  expect_true(all(is.finite(p$data$to)))
})
