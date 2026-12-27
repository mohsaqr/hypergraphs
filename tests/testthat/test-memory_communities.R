# Tests for hg_communities(): the map equation for memory networks
# (Rosvall et al. 2014; Edler, Bohlin & Rosvall 2017).

# ---- fixtures ---------------------------------------------------------------

# A HON-shaped object carrying only the state network, for hand-built
# networks whose flows are known in closed form.
.cm_fake_hon <- function(W) structure(list(weights = W), class = "net_hon")

# Sparse memory network with the flows of Edler et al. (2017), Fig. 4: five
# physical nodes, a red module (a, b and the centre i) and a blue module
# (c, d and i); in the centre the walker switches module at rate r / 2.
# Every state node has flow 1/6 and each module exit flow r / 12.
.cm_edler <- function(r) {
  s <- c("a", "b", "b -> i", "c", "d", "d -> i")
  W <- matrix(0, 6, 6, dimnames = list(s, s))
  W["a", "b"] <- 1
  W["b", "b -> i"] <- 1
  W["b -> i", "a"] <- 1 - r / 2
  W["b -> i", "c"] <- r / 2
  W["c", "d"] <- 1
  W["d", "d -> i"] <- 1
  W["d -> i", "c"] <- 1 - r / 2
  W["d -> i", "a"] <- r / 2
  W
}

.cm_H <- function(p) {
  p <- p / sum(p)
  -sum(p * log2(p))
}

.cm_toy_seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
                     c("c", "h", "d", "c", "h", "d", "c"),
                     c("a", "h", "b", "a", "h", "b"),
                     c("c", "h", "d", "c", "h", "d"))

# Planted memory modules: a ring of K cliques, neighbouring cliques share one
# node. Inside a clique the walker moves uniformly; on reaching a shared node
# it switches clique with probability eps. A second-order state "u -> v"
# knows its clique, a first-order view of a shared node does not.
.cm_sim_ring <- function(n_seq = 200L, len = 40L, K = 4L, m = 4L,
                         eps = 0.05, seed = 1L) {
  set.seed(seed)
  shared <- sprintf("s%d", seq_len(K))
  cliques <- lapply(seq_len(K), function(k) {
    c(shared[k], sprintf("p%d_%d", k, seq_len(m - 2L)), shared[k %% K + 1L])
  })
  lapply(seq_len(n_seq), function(i) {
    cm <- sample.int(K, 1L)
    start <- list(v = sample(cliques[[cm]], 1L), cm = cm)
    # a simulated walk is sequential: the steps are carried by Reduce()
    steps <- Reduce(function(state, t) {
      v <- sample(setdiff(cliques[[state$cm]], state$v), 1L)
      other <- setdiff(which(vapply(cliques, function(cl) v %in% cl,
                                    logical(1L))), state$cm)
      switch_now <- length(other) > 0L && stats::runif(1L) < eps
      list(v = v, cm = if (switch_now) other else state$cm)
    }, seq.int(2L, len), start, accumulate = TRUE)
    vapply(steps, function(state) state$v, character(1L))
  })
}

.cm_ring_truth <- function(states, K = 4L, m = 4L) {
  shared <- sprintf("s%d", seq_len(K))
  cliques <- lapply(seq_len(K), function(k) {
    c(shared[k], sprintf("p%d_%d", k, seq_len(m - 2L)), shared[k %% K + 1L])
  })
  vapply(strsplit(states, " -> ", fixed = TRUE), function(p) {
    last2 <- utils::tail(p, 2L)
    ks <- which(vapply(cliques, function(cl) all(last2 %in% cl), logical(1L)))
    if (length(ks) == 1L) ks else NA_integer_
  }, integer(1L))
}

# All set partitions of n items as restricted growth strings.
.cm_set_partitions <- function(n) {
  grow <- function(prefix) {
    if (length(prefix) == n) return(list(prefix))
    unlist(lapply(seq_len(max(prefix) + 1L), function(k) grow(c(prefix, k))),
           recursive = FALSE)
  }
  grow(1L)
}

# ---- codelength: hand-computed values from the paper ------------------------

test_that("codelength reproduces Edler et al. (2017) Eq. 31 and Eq. 32", {
  skip_on_cran()
  for (r in c(1, 0.5, 0.1)) {
    hon <- .cm_fake_hon(.cm_edler(r))
    one <- hg_communities(hon, partition = c(a = 1, b = 1, "b -> i" = 1,
                                              c = 1, d = 1, "d -> i" = 1), seed = 1)
    two <- hg_communities(hon, partition = c(a = 1, b = 1, "b -> i" = 1,
                                              c = 2, d = 2, "d -> i" = 2), seed = 1)
    cl1 <- hg_get(one, what = "codelength")
    cl2 <- hg_get(two, what = "codelength")
    # Eq. 31: shared codewords for the centre give H(1/6,1/6,1/6,1/6,2/6)
    eq31 <- .cm_H(c(1, 1, 1, 1, 2) / 6)
    # Eq. 32: (r/6) H(r/12, r/12) + 2 (6 + r)/12 H(1/6, 1/6, 1/6, r/12)
    eq32 <- (r / 6) * .cm_H(c(r, r) / 12) +
      2 * (6 + r) / 12 * .cm_H(c(1 / 6, 1 / 6, 1 / 6, r / 12))
    expect_equal(cl1$codelength[1L], eq31, tolerance = 1e-12)
    expect_equal(cl2$codelength[1L], eq32, tolerance = 1e-12)
  }
  # the paper's printed approximations
  expect_equal(round(.cm_H(c(1, 1, 1, 1, 2) / 6), 2), 2.25)
  two_r1 <- hg_communities(.cm_fake_hon(.cm_edler(1)),
                            partition = c(a = 1, b = 1, "b -> i" = 1,
                                          c = 2, d = 2, "d -> i" = 2), seed = 1)
  expect_equal(round(hg_get(two_r1, what = "codelength")$codelength[1L],
                     2), 2.44)
})

test_that("state nodes of one physical node share a codeword (Eq. 29 vs 31)", {
  W <- .cm_edler(1)
  fl <- hypergraphs:::.hcm_flow(unname(W), 0.15)
  expect_equal(fl$node_flow, rep(1 / 6, 6), tolerance = 1e-12)
  # six virtual physical nodes: Eq. 29, log2(6) ~ 2.58
  virt <- hypergraphs:::.hcm_codelength(fl, seq_len(6), rep(1L, 6))
  expect_equal(virt$codelength, log2(6), tolerance = 1e-12)
  # proper physical nodes (b -> i and d -> i are both i): Eq. 31
  phys <- c(1L, 2L, 3L, 4L, 5L, 3L)
  real <- hypergraphs:::.hcm_codelength(fl, phys, rep(1L, 6))
  expect_equal(real$codelength, .cm_H(c(1, 1, 1, 1, 2) / 6), tolerance = 1e-12)
  expect_lt(real$codelength, virt$codelength)
  # two modules: Eq. 30 equals Eq. 32 because no module holds two state
  # nodes of one physical node
  two_virt <- hypergraphs:::.hcm_codelength(fl, seq_len(6), rep(1:2, each = 3))
  two_real <- hypergraphs:::.hcm_codelength(fl, phys, rep(1:2, each = 3))
  expect_equal(two_virt$codelength, two_real$codelength, tolerance = 1e-12)
})

test_that("first-order map equation matches Rosvall & Bergstrom (2008) by hand", {
  # three directed 3-cycles joined asymmetrically, so that under unrecorded
  # teleportation the module enter flows are not a permutation of the exit
  # flows (they are with two modules, where exit_1 = enter_2)
  W <- matrix(0, 9, 9)
  W[cbind(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 3, 6, 9, 1, 4),
          c(2, 3, 1, 5, 6, 4, 8, 9, 7, 4, 7, 1, 7, 1))] <-
    c(rep(1, 9), 1, 1, 1, 3, 2)
  fl <- hypergraphs:::.hcm_flow(W, 0.15)
  m <- rep(1:3, each = 3)
  cl <- hypergraphs:::.hcm_codelength(fl, seq_len(9), m)
  # expanded map equation, recomputed independently from the link flows
  lf <- matrix(0, 9, 9)
  lf[cbind(fl$from, fl$to)] <- fl$flow
  q_exit <- vapply(1:3, function(k) sum(lf[m == k, m != k]), numeric(1))
  q_enter <- vapply(1:3, function(k) sum(lf[m != k, m == k]), numeric(1))
  plogp <- function(x) ifelse(x > 0, x * log2(x), 0)
  expect_gt(abs(sum(plogp(q_enter)) - sum(plogp(q_exit))), 1e-4)
  p <- fl$node_flow
  p_mod <- vapply(1:3, function(k) sum(p[m == k]), numeric(1))
  hand <- plogp(sum(q_enter)) - sum(plogp(q_enter)) +
    sum(plogp(q_exit + p_mod)) - sum(plogp(q_exit)) - sum(plogp(p))
  expect_equal(cl$codelength, hand, tolerance = 1e-12)
})

# ---- flow and invariants ----------------------------------------------------

test_that("flows are distributions and the one-module code is H(physical flow)", {
  skip_on_cran()
  hon <- hon(.cm_sim_ring(n_seq = 60L, seed = 2L), max_order = 2L)
  fl <- hypergraphs:::.hcm_flow(unname(hon$weights), 0.15)
  expect_equal(sum(fl$flow), 1, tolerance = 1e-12)
  expect_equal(sum(fl$node_flow), 1, tolerance = 1e-12)
  expect_true(all(fl$flow >= 0))
  comm <- hg_communities(hon, partition = stats::setNames(
    rep(1L, nrow(hon$weights)), rownames(hon$weights)), seed = 1)
  phys <- hg_get(comm, what = "physical")
  cl <- hg_get(comm, what = "codelength")
  expect_equal(cl$codelength[1L], .cm_H(phys$flow), tolerance = 1e-12)
  expect_equal(cl$one_level_codelength[1L], .cm_H(phys$flow),
               tolerance = 1e-12)
})

test_that("relabelling modules or reordering states leaves the codelength", {
  skip_on_cran()
  hon <- hon(.cm_sim_ring(n_seq = 60L, seed = 3L), max_order = 2L)
  fl <- hypergraphs:::.hcm_flow(unname(hon$weights), 0.15)
  states <- rownames(hon$weights)
  phys <- match(sub("^.* -> ", "", states), unique(sub("^.* -> ", "", states)))
  set.seed(9)
  m <- sample.int(4L, length(states), replace = TRUE)
  base <- hypergraphs:::.hcm_codelength(fl, phys, m)$codelength
  relab <- hypergraphs:::.hcm_codelength(fl, phys, c(7, 3, 11, 5)[m])$codelength
  expect_equal(relab, base, tolerance = 1e-12)
  perm <- sample.int(length(states))
  Wp <- unname(hon$weights)[perm, perm]
  flp <- hypergraphs:::.hcm_flow(Wp, 0.15)
  expect_equal(flp$node_flow, fl$node_flow[perm], tolerance = 1e-10)
  expect_equal(hypergraphs:::.hcm_codelength(flp, phys[perm], m[perm])$codelength,
               base, tolerance = 1e-10)
})

# ---- search -----------------------------------------------------------------

test_that("the search finds the brute-force optimum on a small memory network", {
  skip_on_cran()
  hon <- hon(.cm_toy_seqs, max_order = 2L)
  states <- rownames(hon$weights)
  phys <- match(sub("^.* -> ", "", states), unique(sub("^.* -> ", "", states)))
  fl <- hypergraphs:::.hcm_flow(unname(hon$weights), 0.15)
  parts <- .cm_set_partitions(length(states))
  expect_length(parts, 877L)  # Bell(7)
  brute <- min(vapply(parts, function(p) {
    hypergraphs:::.hcm_codelength(fl, phys, p)$codelength
  }, numeric(1L)))
  comm <- hg_communities(hon, trials = 5L, seed = 1)
  found <- hg_get(comm, what = "codelength")$codelength[1L]
  expect_equal(found, brute, tolerance = 1e-10)
})

test_that("the bundled ring data are the planted-module simulation", {
  skip_on_cran()
  expect_identical(ring_sequences, .cm_sim_ring(seed = 1L))
  # the bundled truth agrees with the rule it states, on every state it lists
  expect_identical(ring_communities$community,
                   .cm_ring_truth(ring_communities$node))
  expect_false(anyNA(ring_communities$community))
})

test_that("the planted groups of ring_sequences are recovered", {
  skip_on_cran()
  comm <- hg_communities(hon(ring_sequences, max_order = 2L),
                          trials = 10L, seed = 1L)
  agree <- hg_agreement(hg_get(comm), ring_communities, node = "node",
                        label = "community")
  expect_gt(agree$ari, 0.95)
  codes <- hg_get(comm, what = "codelength")
  expect_lt(codes$codelength[1L], codes$codelength[2L] - 1)
})

test_that("planted memory modules are recovered where first order fails", {
  skip_on_cran()
  # five simulated data sets, each searched from its own seed
  res <- lapply(1:5, function(s) {
    hon <- hon(.cm_sim_ring(seed = s), max_order = 2L)
    comm <- hg_communities(hon, trials = 5L, seed = s)
    st <- hg_get(comm)
    truth <- .cm_ring_truth(st$node)
    known <- !is.na(truth)
    cl <- hg_get(comm, what = "codelength")
    data.frame(memory = cl$codelength[1L], first = cl$codelength[2L],
               k_first = cl$n_communities[2L],
               ari = hypergraphs:::.thg_ari(st$community[known], truth[known]))
  })
  res <- do.call(rbind, res)
  expect_true(all(res$memory < res$first - 1))
  expect_true(all(res$k_first == 1L))
  expect_true(all(res$ari > 0.95))
})

test_that("overlap: shared physical nodes sit in two modules", {
  skip_on_cran()
  hon <- hon(.cm_sim_ring(seed = 1L), max_order = 2L)
  comm <- hg_communities(hon, trials = 3L, seed = 1)
  over <- hg_get(comm, what = "physical", overlapping = TRUE)
  expect_setequal(unique(over$state), c("s1", "s2", "s3", "s4"))
  expect_true(all(over$n_communities == 2L))
  shares <- tapply(over$share, over$state, sum)
  expect_equal(as.numeric(shares), rep(1, 4), tolerance = 1e-12)
})

test_that("trials are seeded, reproducible, and restore the caller's RNG", {
  skip_on_cran()
  hon <- hon(.cm_toy_seqs, max_order = 2L)
  set.seed(42)
  before <- .Random.seed
  a <- hg_communities(hon, trials = 3L, seed = 7L)
  expect_identical(.Random.seed, before)
  b <- hg_communities(hon, trials = 3L, seed = 7L)
  expect_identical(hg_get(a), hg_get(b))
  tr <- hg_get(a, what = "trials")
  expect_named(tr, c("run", "codelength", "n_communities", "ari_to_best",
                   "best"))
  expect_equal(nrow(tr), 3L)
  expect_equal(sum(tr$best), 1L)
})

# ---- accessors and methods --------------------------------------------------

test_that("hg_get returns tidy tables for every `what`", {
  hon <- hon(.cm_toy_seqs, max_order = 2L)
  comm <- hg_communities(hon, trials = 2L, seed = 1)
  expect_named(hg_get(comm), c("node", "state", "community", "flow"))
  expect_named(hg_get(comm, what = "physical"),
               c("state", "community", "flow", "share", "n_communities"))
  expect_named(hg_get(comm, what = "modules"),
               c("community", "n_nodes", "n_states", "flow", "exit_flow",
                 "enter_flow"))
  expect_named(hg_get(comm, what = "first_order"),
               c("state", "community", "flow"))
  cl <- hg_get(comm, what = "codelength")
  expect_equal(cl$model, c("memory", "first_order"))
  mods <- hg_get(comm, what = "modules")
  expect_equal(sum(mods$flow), 1, tolerance = 1e-12)
  expect_equal(sum(mods$exit_flow), sum(mods$enter_flow), tolerance = 1e-12)
  one <- hg_get(comm, community = 1L)
  expect_true(all(one$community == 1L))
  expect_equal(nrow(hg_get(comm, what = "physical", overlapping = TRUE)),
               2L)
})

test_that("print and summary are stable", {
  hon <- hon(.cm_toy_seqs, max_order = 2L)
  comm <- hg_communities(hon, trials = 2L, seed = 1)
  expect_snapshot(print(comm))
  out <- summary(comm)
  expect_s3_class(out, "hypergraphs_summary")
  expect_identical(out$codelength, hg_get(comm, what = "codelength"))
})

# Physical-node centres as drawn: the mean of each node's disc outline, in
# the hypergraph's node order.
.cm_drawn_nodes <- function(p, nodes) {
  disc <- Filter(function(l) inherits(l$geom, "GeomPolygon") &&
                   identical(l$aes_params$fill, "#000000"), p$layers)[[1L]]$data
  data.frame(node = nodes,
             x = as.numeric(tapply(disc$x, disc$id, mean)),
             y = as.numeric(tapply(disc$y, disc$id, mean)))
}

test_that("the physical view is a community hypergraph with flow circles", {
  skip_on_cran()
  hon <- hon(.cm_sim_ring(seed = 1L), max_order = 2L)
  comm <- hg_communities(hon, trials = 3L, seed = 1)
  spec <- hypergraphs:::.hcm_physical_plot_data(comm)
  phys <- hg_get(comm, what = "physical")
  expect_setequal(spec$hypergraph$nodes, unique(phys$state))
  expect_setequal(colnames(spec$hypergraph$incidence),
                  sprintf("Community %d", 1:4))
  expect_true(is.factor(spec$community))
  expect_identical(levels(spec$community), sprintf("Community %d", 1:4))
  flow <- tapply(phys$flow, phys$state, sum)
  expect_equal(spec$sizes$value, as.numeric(flow[spec$sizes$node]))
  W1 <- comm$physical_weights
  expect_equal(nrow(spec$moves), sum(W1 > 0))
  expect_equal(sum(spec$moves$weight), sum(W1))

  p <- plot(comm)
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_identical(p$labels$title, "4 communities, 4 shared states")
  expect_match(p$labels$caption, "Circle area: the flow of the state",
               fixed = TRUE)
  expect_match(p$labels$caption, "Triangle: points to the state", fixed = TRUE)
  expect_match(p$labels$caption, "4 memory nodes with no flow not drawn",
               fixed = TRUE)
  fill_scale <- p$scales$get_scales("fill")
  expect_true(fill_scale$is_discrete())
  expect_identical(fill_scale$name, "Community")
  # the blob look: a title box per community with its flow, legend below,
  # haloed labels, wide margins
  expect_identical(p$theme$legend.position, "bottom")
  expect_equal(as.numeric(p$theme$plot.margin), c(40, 130, 30, 130))
  # the key one sentence to a line, left-aligned under the whole plot
  expect_identical(strsplit(p$labels$caption, "\n", fixed = TRUE)[[1L]][2L],
                   "Triangle: points to the state the walk most often moves to next.")
  expect_identical(p$theme$plot.caption.position, "plot")
  boxes <- Filter(function(l) inherits(l$geom, "GeomLabel"), p$layers)
  expect_length(boxes, 1L)
  module_flow <- tapply(comm$states$flow, comm$states$community, sum)
  # zero-flow modules hold no physical node and are not drawn
  module_flow <- module_flow[module_flow > 0]
  expect_setequal(boxes[[1L]]$data$label,
                  sprintf("Community %d\n%s flow", as.integer(names(module_flow)),
                          hypergraphs:::.thg_comma(as.numeric(module_flow), count = TRUE)))
  expect_identical(spec$flow,
                   stats::setNames(as.numeric(module_flow),
                                   sprintf("Community %s", names(module_flow))))
  texts <- Filter(function(l) inherits(l$geom, "GeomText"), p$layers)
  expect_length(texts, 17L)

  # every shared node lies inside the pebble of each of its communities; a
  # single-community node's pebble is its community's Okabe-Ito colour
  hulls <- p$layers[[1L]]$data
  hull_fill <- built$data[[1L]]
  drawn <- .cm_drawn_nodes(p, spec$hypergraph$nodes)
  palette <- stats::setNames(hypergraphs:::.thg_okabe_ito[1:4],
                             sprintf("Community %d", 1:4))
  inside <- function(v, k) {
    ring <- hulls[hulls$hyperedge == sprintf("Community %d", k), ]
    hypergraphs:::.thg_in_convex(ring$x, ring$y, drawn$x[drawn$node == v],
                               drawn$y[drawn$node == v])
  }
  shared <- phys[phys$n_communities > 1L, ]
  expect_equal(length(unique(shared$state)), 4L)
  expect_true(all(mapply(inside, shared$state, shared$community)))
  single <- phys[phys$n_communities == 1L, ]
  expect_true(all(mapply(inside, single$state, single$community)))
  group_of <- levels(hulls$hyperedge)[hull_fill$group]
  pebble_colour <- vapply(split(hull_fill$fill, group_of), unique,
                          character(1L))
  expect_identical(unname(pebble_colour[sprintf("Community %d", single$community)]),
                   unname(palette[sprintf("Community %d", single$community)]))

  # `...` reaches plot.net_hg()
  outside <- plot(comm, arrow_style = "outside", seed = 2L)
  expect_s3_class(outside, "ggplot")
  expect_error(plot(comm, node_fill = "not a colour"),
               class = "hypergraphs_bad_input")
})

test_that("the physical view of human_long names its one-node community", {
  skip_on_cran()
  # One trajectory per session, ordered within it (Nestimate's hon()
  # reads sequences, not a long table).
  ord <- order(human_long$session_id, human_long$order_in_session)
  seqs <- split(human_long$code[ord], human_long$session_id[ord])
  human <- hon(seqs, max_order = 2L, min_freq = 10L)
  comm <- hg_communities(human, trials = 3L, seed = 1)
  p <- plot(comm)
  expect_s3_class(p, "ggplot")
  lone <- hg_get(comm, what = "modules")
  lone <- lone$community[lone$n_physical == 1L & lone$flow > 0]
  if (length(lone)) {
    expect_match(p$labels$caption,
                 sprintf("Community %d (", lone[1L]), fixed = TRUE)
    expect_false(sprintf("Community %d", lone[1L]) %in%
                   levels(hypergraphs:::.hcm_physical_plot_data(comm)$community))
  }
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("the state view draws memory nodes inside community pebbles", {
  skip_on_cran()
  hon <- hon(.cm_sim_ring(seed = 1L), max_order = 2L)
  comm <- hg_communities(hon, trials = 3L, seed = 1)
  states <- hg_get(comm)
  zero <- states$flow <= 0
  spec <- hypergraphs:::.hcm_state_plot_data(comm, FALSE)
  # every memory node with flow, in its own community's hyperedge
  drawn <- hg_get(spec$hypergraph, what = "memberships")
  expect_setequal(drawn$node, states$node[!zero])
  expect_identical(
    sub("Community ", "", drawn$hyperedge),
    as.character(states$community[match(drawn$node, states$node)]))
  expect_equal(spec$sizes$value,
               states$flow[match(spec$sizes$node, states$node)])
  expect_equal(spec$n_hidden, sum(zero))
  everything <- hypergraphs:::.hcm_state_plot_data(comm, TRUE)
  expect_equal(nrow(everything$sizes), nrow(states))
  expect_equal(everything$n_hidden, 0L)
  expect_error(plot(comm, show_zero_flow = NA))
})

test_that("the network views draw the TNA plot with community overlays", {
  skip_on_cran()
  hon <- hon(.cm_sim_ring(seed = 1L), max_order = 2L)
  comm <- hg_communities(hon, trials = 3L, seed = 1)
  okabe <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
             "#D55E00", "#CC79A7", "#999999")
  physical <- hypergraphs:::.hcm_overlay_args(comm, "network", FALSE)$args
  # the state network, rows of transition probabilities
  expect_equal(unname(rowSums(physical$x)),
               rep(1, nrow(physical$x)), tolerance = 1e-12)
  expect_true(physical$tna_styling)
  # every community's blob holds its states; shared states lie in two
  overlap <- hg_get(comm, what = "physical", overlapping = TRUE)
  in_blobs <- table(unlist(physical$communities))
  expect_true(all(in_blobs[unique(overlap$state)] == 2L))
  expect_true(all(physical$node_fill %in% okabe))
  expect_identical(physical$title, "4 communities, 4 shared states")
  states <- hypergraphs:::.hcm_overlay_args(comm, "states", FALSE)
  shown <- subset(hg_get(comm), flow > 0)
  expect_setequal(rownames(states$args$x), shown$node)
  expect_identical(
    unname(unlist(lapply(names(states$args$communities), \(k)
      rep(sub("Community ", "", k), length(states$args$communities[[k]]))))),
    as.character(shown$community[match(unlist(states$args$communities),
                                       shown$node)]))
  expect_identical(states$args$edge_label_style, "none")
  expect_match(states$args$title, "with no flow not drawn", fixed = TRUE)
  expect_equal(states$n_hidden, sum(hg_get(comm)$flow <= 0))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(comm, type = "network"), comm)
  expect_identical(plot(comm, type = "states"), comm)
  seen <- NULL
  testthat::local_mocked_bindings(
    overlay_communities = function(x, communities, ...) {
      seen <<- list(...)
      invisible(NULL)
    },
    .package = "cograph")
  plot(comm, type = "network", edge_label_style = "none")
  expect_identical(seen$edge_label_style, "none")
})

# ---- error paths ------------------------------------------------------------

test_that("bad input raises classed conditions", {
  hon <- hon(.cm_toy_seqs, max_order = 2L)
  expect_error(hg_communities(list()), class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, trials = 0), class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, trials = 1.5), class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, teleportation = 1),
               class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, seed = NA), class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, partition = c(a = 1)),
               class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, partition = 1:7),
               class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, partition = data.frame(x = 1)),
               class = "hypergraphs_bad_input")
  expect_error(plot(hg_communities(hon, trials = 1L), type = "nope"))
})

test_that("teleportation = 0 on a reducible walk is hypergraphs_not_ergodic", {
  # two disconnected cycles: no unique stationary flow without teleportation
  s <- c("a", "b", "c", "d")
  W <- matrix(0, 4, 4, dimnames = list(s, s))
  W["a", "b"] <- W["b", "a"] <- W["c", "d"] <- W["d", "c"] <- 1
  expect_error(hg_communities(.cm_fake_hon(W), teleportation = 0),
               class = "hypergraphs_not_ergodic")
  # with teleportation the flow exists and splits into the two cycles
  comm <- hg_communities(.cm_fake_hon(W), trials = 2L, seed = 1)
  expect_equal(nrow(hg_get(comm, what = "modules")), 2L)
})

# ---- State labels holding the arrow (M07) ----------------------------------

test_that("hg_communities() refuses a network whose states hold the arrow", {
  # build_hon() (Nestimate >= 1.0.20) and hon() refuse such labels, so the
  # label is given after the build, as in a net_hon made by other code
  net <- Nestimate::build_hon(rep(list(c("x", "c", "x", "c")), 2L),
                              max_order = 1L)
  net$first_order_states <- sub("x", "a -> b", net$first_order_states,
                                fixed = TRUE)
  expect_error(hg_communities(net, trials = 1L),
               class = "hypergraphs_bad_input")
})

# ---- Zero-entropy networks (M11) -------------------------------------------

test_that("savings are 0, not NaN, when the walk needs no bits", {
  comm <- hg_communities(hon(list(c("a", "a", "a")), max_order = 1L),
                         trials = 1L, seed = 1)
  cl <- hg_get(comm, what = "codelength")
  expect_identical(cl$one_level_codelength, c(0, 0))
  expect_identical(cl$savings_pct, c(0, 0))
  expect_identical(.hcm_savings_pct(1, 2), 50)
})

# ---- Duplicated partition names (M12) --------------------------------------

test_that("a partition naming a node twice is refused in either form", {
  expect_error(.hcm_partition(c(a = 1, a = 2), "a"),
               class = "hypergraphs_bad_input")
  expect_error(.hcm_partition(data.frame(node = c("a", "a"),
                                         community = c(1, 2)), "a"),
               class = "hypergraphs_bad_input")
  expect_error(.hcm_partition(stats::setNames(c(1, 2), c("a", NA)), "a"),
               class = "hypergraphs_bad_input")
  # a unique, reordered named vector still aligns by node
  expect_identical(.hcm_partition(c(b = 2, a = 1), c("a", "b")), c(1L, 2L))
})

# ---- Community identifiers (M13) -------------------------------------------

test_that("hg_get() refuses a fractional community identifier", {
  comm <- hg_communities(hon(list(c("a", "b", "a", "c", "a", "b")),
                             max_order = 1L), trials = 1L, seed = 1)
  expect_error(hg_get(comm, community = 1.5),
               class = "hypergraphs_bad_input")
  expect_identical(nrow(hg_get(comm, community = 1)),
                   sum(hg_get(comm)$community == 1))
})

test_that("hg_communities() refuses a fractional seed and restores the stream", {
  hon <- hon(.cm_toy_seqs, max_order = 2L)
  expect_error(hg_communities(hon, seed = 1.5), class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, seed = "a"), class = "hypergraphs_bad_input")
  expect_error(hg_communities(hon, seed = c(1, 2)),
               class = "hypergraphs_bad_input")
  # a negative whole seed is a valid set.seed() seed
  expect_s3_class(hg_communities(hon, trials = 1L, seed = -3L),
                  "hypergraphs_memory_communities")
  # with no stream before the call, none is left behind
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    rm(".Random.seed", envir = globalenv())
  }
  hg_communities(hon, trials = 1L, seed = 2L)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})
