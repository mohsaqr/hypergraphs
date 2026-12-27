# ---- Memory-network communities: the map equation on state nodes ----------
#
# Community detection on a higher-order network with the map equation for
# memory networks (Rosvall, Esquivel, Lancichinetti, West & Lambiotte 2014;
# Edler, Bohlin & Rosvall 2017). A HON state "a -> b" is a STATE node of the
# PHYSICAL node b (the last element; same convention as memory_centrality.R).
# State nodes are clustered, but the module codebooks are written over
# physical nodes: state nodes of the same physical node in the same module
# share one codeword (Edler et al. 2017, Eq. 25-26). A physical node whose
# state nodes fall in different modules belongs to all of them, so the
# partition of physical nodes overlaps.
#
# Everything below is written out from the papers; no code is ported.
#
# Flow (Edler et al. 2017, Eq. 8-10, with the teleportation of Lambiotte &
# Rosvall 2012 as implemented in Infomap): the walker follows a link with
# probability 1 - tau and otherwise (and always from a node without
# out-links) restarts at the tail of a link drawn in proportion to its
# weight. Teleportation is UNRECORDED: the map equation encodes only the link
# steps, so link flow is f_uv = pi_u w_uv / w_u renormalised to sum 1, and a
# state's flow is its link in-flow. This is exactly what Infomap 2.15.1
# computes for a directed network (local oracle:
# local_testing_and_equivalence/test-equiv-hon-communities-infomap.R).
#
# Codelength (Edler et al. 2017, Eq. 11, 12, 20-22, 24-26), expanded with
# plogp(x) = x log2 x:
#   L = plogp(sum_m q_m_enter) - sum_m plogp(q_m_enter)
#     + sum_m [ plogp(q_m_exit + sum_{a in m} pi_a) - plogp(q_m_exit)
#               - sum_{i phys} plogp(pi_{i cap m}) ]
#
# Search (Edler et al. 2017, Algorithms 3-5): repeated node aggregation with
# local moves to neighbouring or new modules in random sequential order, then
# fine-tuning (re-running the aggregation from single state nodes started in
# their current modules) until the codelength stops decreasing. Coarse-tuning
# (Algorithm 6) is not implemented; more trials compensate.
#
# The node moves are sequential by construction (each move changes the
# module flows the next move is scored against), so a sweep carries the search
# state through the random node order with Reduce(); the sweeps, levels and
# fine-tuning rounds repeat until the codelength stops falling, each bounded.

.hcm_plogp <- function(x) {
  x <- pmax(x, 0)
  out <- x * log2(x)
  out[x <= 0] <- 0
  out
}

#' Raise a classed bad-input error for the communities verb
#' @noRd
.hcm_bad_input <- function(msg) {
  stop(errorCondition(msg, class = "hypergraphs_bad_input", call = NULL))
}

#' Flow on a directed state network (Infomap directed flow model)
#'
#' @param W Square non-negative weight matrix (rows = from).
#' @param tau Teleportation probability in [0, 1).
#' @return list(node_flow, from, to, flow): node flow (link in-flow) and the
#'   link flows of every non-zero link, summing to 1.
#' @noRd
.hcm_flow <- function(W, tau) {
  n <- nrow(W)
  w_out <- rowSums(W)
  if (sum(w_out) <= 0) {
    .hcm_bad_input("the network has no links, so there is no flow to cluster")
  }
  dangling <- w_out <= 0
  P <- W
  P[!dangling, ] <- W[!dangling, , drop = FALSE] / w_out[!dangling]
  v <- w_out / sum(w_out)
  # pi = pi G with G = (1 - tau) P + (tau * [non-dangling] + [dangling]) v'
  restart <- ifelse(dangling, 1, tau)
  G <- (1 - tau) * P + outer(restart, v)
  A <- t(G) - diag(n)
  A[n, ] <- 1
  b <- c(rep(0, n - 1L), 1)
  qa <- qr(A)
  if (qa$rank < n) {
    stop(errorCondition(
      paste0("the walk on this network has no unique stationary flow ",
             "(it is reducible); use `teleportation` > 0"),
      class = c("hypergraphs_not_ergodic", "hypergraphs_bad_input"), call = NULL))
  }
  pi <- qr.solve(qa, b)
  pi <- pmax(pi, 0)
  pi <- pi / sum(pi)
  ij <- which(W > 0, arr.ind = TRUE)
  f <- pi[ij[, 1L]] * P[ij]
  f <- f / sum(f)
  node_flow <- numeric(n)
  inflow <- rowsum(f, ij[, 2L])
  node_flow[as.integer(rownames(inflow))] <- inflow[, 1L]
  list(node_flow = node_flow, from = unname(ij[, 1L]), to = unname(ij[, 2L]),
       flow = f)
}

#' Two-level map-equation codelength of a state-node partition
#'
#' @param fl Output of .hcm_flow().
#' @param phys Integer physical id of every state node (1..n_phys).
#' @param module Integer module of every state node.
#' @return list(codelength, index, module) in bits.
#' @noRd
.hcm_codelength <- function(fl, phys, module) {
  mods <- .ho_sort(unique(module))
  m <- match(module, mods)
  k <- length(mods)
  cross <- m[fl$from] != m[fl$to]
  exit <- vapply(seq_len(k), function(j) sum(fl$flow[cross & m[fl$from] == j]),
                 numeric(1L))
  enter <- vapply(seq_len(k), function(j) sum(fl$flow[cross & m[fl$to] == j]),
                  numeric(1L))
  mod_flow <- vapply(seq_len(k), function(j) sum(fl$node_flow[m == j]),
                     numeric(1L))
  # physical flow inside each module: Edler et al. (2017) Eq. 25
  phys_in_mod <- tapply(fl$node_flow, list(m, phys), sum)
  phys_in_mod[is.na(phys_in_mod)] <- 0
  index <- .hcm_plogp(sum(enter)) - sum(.hcm_plogp(enter))
  modcl <- sum(.hcm_plogp(exit + mod_flow)) - sum(.hcm_plogp(exit)) -
    sum(.hcm_plogp(phys_in_mod))
  list(codelength = index + modcl, index = index, module = modcl)
}

#' Build a search level from state nodes or aggregated modules
#'
#' @param from,to,flow Link flows between level nodes.
#' @param node_flow Flow of each level node.
#' @param node_phys Dense level-node x physical flow matrix.
#' @noRd
.hcm_level <- function(from, to, flow, node_flow, node_phys) {
  n <- length(node_flow)
  keep <- from != to
  from <- from[keep]
  to <- to[keep]
  flow <- flow[keep]
  out_nb <- split(to, factor(from, levels = seq_len(n)))
  out_fl <- split(flow, factor(from, levels = seq_len(n)))
  in_nb <- split(from, factor(to, levels = seq_len(n)))
  in_fl <- split(flow, factor(to, levels = seq_len(n)))
  list(n = n, from = from, to = to, flow = flow, node_flow = node_flow,
       node_phys = node_phys,
       out_nb = lapply(out_nb, as.integer), out_fl = unname(out_fl),
       in_nb = lapply(in_nb, as.integer), in_fl = unname(in_fl),
       out_tot = vapply(out_fl, sum, numeric(1L)),
       in_tot = vapply(in_fl, sum, numeric(1L)))
}

#' Algorithm 4 (optimize) on one level: local moves until no improvement
#'
#' @param lv A level from .hcm_level().
#' @param module Initial integer module per level node (ids in 1..n).
#' @param eps Minimum codelength decrease that counts as a move.
#' @param max_sweeps Bound on sweeps.
#' @return Integer module per level node.
#' @noRd
.hcm_optimize <- function(lv, module, eps = 1e-10, max_sweeps = 100L) {
  n <- lv$n
  cross <- module[lv$from] != module[lv$to]
  exit <- numeric(n)
  enter <- numeric(n)
  ex <- tapply(lv$flow[cross], module[lv$from][cross], sum)
  en <- tapply(lv$flow[cross], module[lv$to][cross], sum)
  exit[as.integer(names(ex))] <- ex
  enter[as.integer(names(en))] <- en
  mflow <- numeric(n)
  mf <- tapply(lv$node_flow, module, sum)
  mflow[as.integer(names(mf))] <- mf
  pm <- matrix(0, nrow = n, ncol = ncol(lv$node_phys))
  pm_used <- rowsum(lv$node_phys, module)
  pm[as.integer(rownames(pm_used)), ] <- pm_used
  state <- list(module = module, exit = exit, enter = enter, mflow = mflow,
                pm = pm, size = tabulate(module, nbins = n),
                total_enter = sum(enter), moved = 0L)
  sweeps <- 0L
  # sweeps until no node moves (bounded by `max_sweeps`); within a sweep the
  # moves are sequential by construction -- each changes the module flows the
  # next node is scored against (Edler et al. 2017, Algorithm 4) -- so the
  # module state is carried through the random order by Reduce()
  repeat {
    sweeps <- sweeps + 1L
    state$moved <- 0L
    state <- Reduce(function(s, x) .hcm_move(lv, s, x, eps), sample.int(n),
                    state)
    if (state$moved == 0L || sweeps >= max_sweeps) break
  }
  state$module
}

#' One local move: node `x` to the neighboring or new module that most
#' shortens the codelength, if any does by more than `eps`
#'
#' @param lv A level from .hcm_level().
#' @param s Search state: module, exit, enter, mflow, pm (module x physical
#'   flow), size, total_enter, moved.
#' @param x The level node to move.
#' @return The updated state.
#' @noRd
.hcm_move <- function(lv, s, x, eps) {
  a <- s$module[x]
  cand <- unique(s$module[c(lv$out_nb[[x]], lv$in_nb[[x]])])
  cand <- cand[cand != a]
  if (s$size[a] > 1L) {
    empty <- which(s$size == 0L)
    if (length(empty)) cand <- c(cand, empty[1L])
  }
  if (!length(cand)) return(s)
  pl <- .hcm_plogp
  om <- s$module[lv$out_nb[[x]]]
  im <- s$module[lv$in_nb[[x]]]
  o_to <- function(mm) vapply(mm, function(j) sum(lv$out_fl[[x]][om == j]),
                              numeric(1L))
  i_from <- function(mm) vapply(mm, function(j) sum(lv$in_fl[[x]][im == j]),
                                numeric(1L))
  ox <- lv$out_tot[x]
  ix <- lv$in_tot[x]
  fx <- lv$node_flow[x]
  oA <- o_to(a)
  iA <- i_from(a)
  oB <- o_to(cand)
  iB <- i_from(cand)
  exA2 <- s$exit[a] - (ox - oA) + iA
  enA2 <- s$enter[a] - (ix - iA) + oA
  exB2 <- s$exit[cand] + (ox - oB) - iB
  enB2 <- s$enter[cand] + (ix - iB) - oB
  flA2 <- s$mflow[a] - fx
  flB2 <- s$mflow[cand] + fx
  te2 <- s$total_enter - s$enter[a] - s$enter[cand] + enA2 + enB2
  ph <- which(lv$node_phys[x, ] > 0)
  px <- lv$node_phys[x, ph]
  pA <- s$pm[a, ph]
  pB <- s$pm[cand, ph, drop = FALSE]
  d_phys_A <- sum(pl(pA - px) - pl(pA))
  d_phys_B <- rowSums(pl(sweep(pB, 2L, px, `+`)) - pl(pB))
  delta <- (pl(te2) - pl(s$total_enter)) -
    (pl(enA2) + pl(enB2) - pl(s$enter[a]) - pl(s$enter[cand])) +
    (pl(exA2 + flA2) - pl(s$exit[a] + s$mflow[a]) +
       pl(exB2 + flB2) - pl(s$exit[cand] + s$mflow[cand])) -
    (pl(exA2) - pl(s$exit[a]) + pl(exB2) - pl(s$exit[cand])) -
    (d_phys_A + d_phys_B)
  best <- which.min(delta)
  if (delta[best] >= -eps) return(s)
  b <- cand[best]
  s$total_enter <- te2[best]
  s$exit[c(a, b)] <- c(exA2, exB2[best])
  s$enter[c(a, b)] <- c(enA2, enB2[best])
  s$mflow[c(a, b)] <- c(flA2, flB2[best])
  s$pm[a, ph] <- pmax(pA - px, 0)
  s$pm[b, ph] <- pB[best, ] + px
  s$size[c(a, b)] <- s$size[c(a, b)] + c(-1L, 1L)
  s$module[x] <- b
  s$moved <- s$moved + 1L
  s
}

#' Algorithm 3: repeated node aggregation from an initial state partition
#'
#' @param fl Flow list; @param phys physical id per state; @param n_phys.
#' @param init Integer module per state node (ids in 1..n).
#' @return Integer module per state node.
#' @noRd
.hcm_aggregate <- function(fl, phys, n_phys, init, eps = 1e-10,
                           max_levels = 50L) {
  n <- length(fl$node_flow)
  node_phys <- matrix(0, n, n_phys)
  node_phys[cbind(seq_len(n), phys)] <- fl$node_flow
  # state -> current level node
  map <- seq_len(n)
  lv <- .hcm_level(fl$from, fl$to, fl$flow, fl$node_flow, node_phys)
  module <- init
  l_old <- .hcm_codelength(fl, phys, module[map])$codelength
  levels_done <- 0L
  repeat {
    levels_done <- levels_done + 1L
    module <- .hcm_optimize(lv, module, eps = eps)
    state_mod <- module[map]
    l_new <- .hcm_codelength(fl, phys, state_mod)$codelength
    k <- length(unique(module))
    if (l_new - l_old > -eps || k == 1L || k == lv$n ||
        levels_done >= max_levels) {
      break
    }
    l_old <- l_new
    # rebuild the network with modules as nodes
    ids <- .ho_sort(unique(module))
    new <- match(module, ids)
    map <- new[map]
    agg <- stats::aggregate(
      lv$flow, by = list(from = new[lv$from], to = new[lv$to]), FUN = sum)
    np <- rowsum(lv$node_phys, new, reorder = TRUE)
    nf <- as.numeric(rowsum(lv$node_flow, new, reorder = TRUE))
    lv <- .hcm_level(agg$from, agg$to, agg$x, nf, matrix(np, ncol = n_phys))
    module <- seq_len(lv$n)
  }
  module[map]
}

#' One trial: aggregation from singletons, then fine-tuning (Algorithms 2-5)
#' @noRd
.hcm_trial <- function(fl, phys, n_phys, eps = 1e-10, max_tune = 10L) {
  n <- length(fl$node_flow)
  mod <- .hcm_aggregate(fl, phys, n_phys, seq_len(n), eps = eps)
  l_old <- .hcm_codelength(fl, phys, mod)$codelength
  tunes <- 0L
  repeat {
    tunes <- tunes + 1L
    init <- match(mod, .ho_sort(unique(mod)))
    cand <- .hcm_aggregate(fl, phys, n_phys, init, eps = eps)
    l_new <- .hcm_codelength(fl, phys, cand)$codelength
    if (l_new < l_old) mod <- cand
    if (l_new - l_old > -eps || tunes >= max_tune) break
    l_old <- l_new
  }
  mod
}

#' Relabel modules 1..M by decreasing flow (ties: first state)
#' @noRd
.hcm_relabel <- function(module, node_flow) {
  # flows equal up to rounding are ties, so the first-node rule decides them
  # the same way on every platform instead of the last bits of a sum
  mf <- signif(tapply(node_flow, module, sum), 12)
  first <- tapply(seq_along(module), module, min)
  ids <- names(mf)[.ho_order(-mf, first)]
  match(as.character(module), ids)
}

#' Search: several trials from seeded random orders, keep the best
#' @return list(module, codelength, trials data.frame, partitions)
#' @noRd
.hcm_search <- function(fl, phys, n_phys, trials) {
  parts <- lapply(seq_len(trials), function(t) {
    .hcm_relabel(.hcm_trial(fl, phys, n_phys), fl$node_flow)
  })
  cls <- vapply(parts, function(p) .hcm_codelength(fl, phys, p)$codelength,
                numeric(1L))
  # ties (a zero-flow state placed alone or not codes identically): prefer
  # the partition with fewer modules, then the earlier trial
  n_mod <- vapply(parts, function(p) length(unique(p)), integer(1L))
  tied <- which(cls - min(cls) < 1e-10)
  best <- tied[.ho_order(n_mod[tied], tied)][1L]
  list(module = parts[[best]], codelength = cls[best], codelengths = cls,
       partitions = parts, best = best)
}

#' Resolve a user partition onto the state nodes
#' @noRd
.hcm_partition <- function(partition, states) {
  if (is.data.frame(partition)) {
    if (!all(c("node", "community") %in% names(partition))) {
      .hcm_bad_input(
        "a `partition` data.frame needs `node` and `community` columns")
    }
    if (anyDuplicated(partition$node)) {
      .hcm_bad_input("`partition` lists a node more than once")
    }
    partition <- stats::setNames(partition$community,
                                 as.character(partition$node))
  }
  if (!is.atomic(partition) || is.null(names(partition))) {
    .hcm_bad_input(paste0("`partition` must be a named vector (names = node ",
                          "labels) or a data.frame with `node` and ",
                          "`community`"))
  }
  # both forms are checked once normalised: a node named twice would be
  # resolved silently by whichever entry comes first
  node_names <- names(partition)
  if (anyNA(node_names) || any(!nzchar(node_names))) {
    .hcm_bad_input("`partition` has a missing or empty node name")
  }
  if (anyDuplicated(node_names)) {
    .hcm_bad_input("`partition` lists a node more than once")
  }
  missing_states <- setdiff(states, names(partition))
  if (length(missing_states)) {
    .hcm_bad_input(sprintf("`partition` does not cover state(s): %s",
                           paste(utils::head(missing_states, 5L),
                                 collapse = ", ")))
  }
  lab <- partition[states]
  if (anyNA(lab)) .hcm_bad_input("`partition` has missing community labels")
  match(as.character(lab), unique(as.character(lab)))
}

#' Percentage of the one-module codelength a partition saves
#'
#' A network whose walk needs no bits (one state, or every step
#' deterministic and inside one module) has a zero one-module codelength;
#' there is nothing to save, so the saving is 0 rather than 0 / 0.
#' @noRd
.hcm_savings_pct <- function(codelength, one_level) {
  if (one_level > 0) 100 * (1 - codelength / one_level) else 0
}

#' Pairwise adjusted Rand index between trial partitions
#' @noRd
.hcm_trial_ari <- function(parts) {
  k <- length(parts)
  if (k < 2L) return(NA_real_)
  pairs <- utils::combn(k, 2L)
  vapply(seq_len(ncol(pairs)), function(j) {
    .thg_ari(parts[[pairs[1L, j]]], parts[[pairs[2L, j]]])
  }, numeric(1L))
}

#' Memory-network communities with the map equation
#'
#' @description
#' Identifies communities (modules) in a higher-order network by
#' minimizing the map equation for memory networks.
#'
#' The method assigns higher-order state nodes to modules while encoding
#' flow in terms of physical nodes. For example, the state node
#' `"a -> b"` represents the physical node `b` reached from `a`.
#' State nodes representing the same physical node share a codeword
#' if they belong to the same module.
#'
#' Unlike ordinary first-order Infomap applied to the state-node
#' network, this approach distinguishes between state nodes and
#' physical nodes when encoding flow. A physical node may belong
#' to several modules if its state nodes are assigned to different
#' modules. The resulting communities of physical nodes may therefore
#' overlap.
#'
#' A community search is also performed on a first-order network
#' constructed by projecting the memory network's link flow onto its
#' physical nodes. Comparing the resulting codelengths indicates
#' whether a memory-network description provides a more compact
#' representation of flow than a first-order description.
#'
#' @details
#' \strong{Flow.}
#' State-node visit rates are obtained from the stationary distribution
#' of a random walk on the higher-order network, with transition
#' probabilities
#' \eqn{P_{\alpha\beta} = w_{\alpha\beta}/w_\alpha},
#' where \eqn{w_{\alpha\beta}} is the weight of the directed link from
#' state node \eqn{\alpha} to state node \eqn{\beta}, and
#' \eqn{w_\alpha} is the total outgoing link weight of state node
#' \eqn{\alpha}.
#'
#' With probability `teleportation` (\eqn{\tau}), or whenever the
#' walker reaches a state node with no outgoing links, the walker
#' restarts at the source of a link selected with probability
#' proportional to its weight (teleportation to links).
#'
#' Teleportation is unrecorded: only transitions along network links
#' contribute to the encoded flow. The link flows
#' \eqn{f_{\alpha\beta} = \pi_\alpha P_{\alpha\beta}} are normalized
#' to sum to one, and each state node's flow is given by the sum of
#' its incoming link flows.
#'
#' This is the directed flow model used by Infomap. The resulting
#' node flows and codelengths match those of the Python `infomap`
#' package, version 2.15.1. Setting `teleportation = 0` uses the
#' stationary distribution without teleportation and requires an
#' irreducible Markov chain.
#'
#' \strong{Codelength.}
#' Let \eqn{q^{in}_m} and \eqn{q^{out}_m} denote the rates of
#' flow entering and leaving module \eqn{m}, respectively. The flow
#' associated with physical node \eqn{i} within module \eqn{m} is
#' \eqn{\pi_{i \cap m} = \sum_{\beta_i \in m} \pi_{\beta_i}},
#' obtained by summing the flows of its state nodes assigned to
#' that module.
#'
#' The map equation gives the codelength of a partition \eqn{M} as
#' \deqn{L(M) = q^{in} H(Q) + \sum_m p_m H(P_m),}
#' where \eqn{q^{in} = \sum_m q^{in}_m} is the total module
#' entry rate and \eqn{H(Q)} is the entropy of the normalized
#' module entry rates \eqn{q^{in}_m / q^{in}}.
#'
#' For each module, \eqn{p_m = q^{out}_m + \sum_i \pi_{i \cap m}}
#' is the rate of use of its codebook, and \eqn{H(P_m)} is the
#' entropy of the exit and physical-node flows
#' \eqn{\{q^{out}_m, \pi_{i \cap m}\}}, normalized by \eqn{p_m}.
#' The codelength of a partition containing a single module is the
#' entropy of the physical-node flow distribution.
#'
#' \strong{Search.}
#' Initially, each state node is assigned to its own module.
#' State nodes are then visited sequentially in random order and
#' moved to the neighboring module or a new module that yields
#' the greatest decrease in codelength.
#'
#' Modules are subsequently aggregated into nodes, and the procedure
#' is repeated until the codelength no longer decreases. This
#' multilevel search uses the node aggregation strategy of the
#' Louvain algorithm.
#'
#' The partition is fine-tuned by restarting the aggregation
#' procedure from individual state nodes while retaining their
#' current module assignments. Coarse-tuning is not implemented.
#'
#' The search is repeated for `trials` independent runs using a
#' single seeded random-number stream. The partition with the
#' shortest codelength is retained. The results of all trials,
#' including their agreement with the retained partition as
#' measured by the adjusted Rand index, can be obtained with
#' `hg_get(x, what = "trials")`.
#'
#' \strong{First-order comparison.}
#' The memory network's link flows are aggregated by physical node
#' to construct a weighted first-order network:
#' \deqn{w_{ij} = \sum_{\alpha_i, \beta_j} f_{\alpha\beta}.}
#' Here, the sum is over state nodes representing physical nodes
#' \eqn{i} and \eqn{j}, respectively. The resulting network is
#' analyzed using the same flow model and number of search trials
#' as the memory network.
#'
#' @param x A `net_hon` object returned by [hon()].
#' @param partition `NULL` (the default) to search for a partition,
#'   or an existing partition of state nodes to evaluate without
#'   searching. Supply either a named vector of community assignments,
#'   with state-node labels as names (as returned by
#'   `hg_get(hon, what = "nodes")`), or a `data.frame` with columns
#'   `node` and `community`.
#' @param trials Number of independent community search trials.
#'   Defaults to `10`. If `partition` is supplied, this argument
#'   applies only to the first-order community search.
#' @param teleportation Numeric teleportation probability
#'   \eqn{\tau \in [0, 1)}. Defaults to `0.15`, the default
#'   used by Infomap.
#' @param seed A whole number that seeds the random ordering of nodes
#'   during the search, or `NULL` (the default) to draw that number from
#'   the current random number stream, so that a session seeded with
#'   `set.seed()` gives the same communities each time. With a seed
#'   supplied, the caller's random number stream is restored on exit. With
#'   `NULL` it moves on by one draw. The seed that was used is printed with
#'   the result.
#' @return A `hypergraphs_memory_communities` object. Its components
#'   can be extracted with [hg_get()] using the following values of
#'   `what`:
#'   \describe{
#'     \item{`"states"`}{State-node assignments, with one row per
#'       state node.}
#'     \item{`"physical"`}{Physical-node assignments, with one row
#'       per physical node and module combination.}
#'     \item{`"modules"`}{Module-level results.}
#'     \item{`"trials"`}{Results of the community search trials.}
#'     \item{`"first_order"`}{Results for the projected first-order
#'       network.}
#'     \item{`"codelength"`}{Codelength results.}
#'   }
#'   See [hg_get.hypergraphs_memory_communities()] for details.
#' @section Conditions:
#' A `hypergraphs_bad_input` error is raised if `x` is not a
#' `net_hon` object, an argument is invalid, or the supplied
#' partition does not cover every state node.
#'
#' A `hypergraphs_not_ergodic` error is raised if
#' `teleportation = 0` and the random walk has no unique
#' stationary flow.
#' @examples
#' seqs <- list(c("a", "h", "b", "a", "h", "b", "a"),
#'              c("c", "h", "d", "c", "h", "d", "c"),
#'              c("a", "h", "b", "a", "h", "b"),
#'              c("c", "h", "d", "c", "h", "d"))
#' hon <- hon(seqs, max_order = 2L)
#' comm <- hg_communities(hon, trials = 3L, seed = 1)
#' comm
#' summary(comm)
#' hg_get(comm)
#' hg_get(comm, what = "physical")
#' @param ... Must be empty. Supplying an argument specific to the
#'   hypergraph method raises a `hypergraphs_bad_input` error.
#' @export
hg_communities.net_hon <- function(x, partition = NULL, trials = 10L,
                                   teleportation = 0.15, seed = NULL, ...) {
  .ho_no_dots(..., .for = "a memory network")
  hon <- x
  if (!inherits(hon, "net_hon")) {
    .hcm_bad_input("`x` must be a net_hon from hon()")
  }
  whole <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 &&
      abs(x - round(x)) < sqrt(.Machine$double.eps)
  }
  if (!whole(trials)) .hcm_bad_input("`trials` must be one whole number >= 1")
  if (!(is.numeric(teleportation) && length(teleportation) == 1L &&
        is.finite(teleportation) && teleportation >= 0 && teleportation < 1)) {
    .hcm_bad_input("`teleportation` must be a single number in [0, 1)")
  }
  # a fractional seed would be truncated by set.seed(), so it is refused
  if (!is.null(seed)) {
    seed <- .ho_check_count(seed, "seed", min = -.Machine$integer.max)
  }
  trials <- as.integer(trials)
  W <- hon$weights
  if (!is.matrix(W) || nrow(W) < 1L) {
    .hcm_bad_input("`hon` has no state network to cluster")
  }
  # the physical state of a memory node is read off its " -> " label, so a
  # state label holding the arrow would be read as a history
  .hon_check_states(hon$first_order_states)
  states <- rownames(W)
  phys_label <- vapply(strsplit(states, " -> ", fixed = TRUE),
                       function(p) p[length(p)], character(1L))
  phys_names <- .ho_sort(unique(phys_label))
  phys <- match(phys_label, phys_names)
  n_phys <- length(phys_names)

  # scoped RNG: with `seed = NULL` the seed is drawn from the caller's
  # stream, which moves on by that draw; the stream as it then stands is
  # restored on exit
  seed <- .ho_resolve_seed(seed)
  .ho_local_seed(seed)

  fl <- .hcm_flow(unname(W), teleportation)

  if (is.null(partition)) {
    srch <- .hcm_search(fl, phys, n_phys, trials)
    module <- srch$module
    # agreement over states that carry flow: a zero-flow state (reached only
    # by teleportation) can sit anywhere at no codelength cost
    carries <- fl$node_flow > 0
    trial_ari <- vapply(srch$partitions, function(p) {
      .thg_ari(p[carries], module[carries])
    }, numeric(1L))
    trial_tab <- data.frame(
      run = seq_len(trials),
      codelength = srch$codelengths,
      n_communities = vapply(srch$partitions, function(p) length(unique(p)),
                             integer(1L)),
      ari_to_best = trial_ari,
      best = seq_len(trials) == srch$best,
      stringsAsFactors = FALSE)
    pair_ari <- .hcm_trial_ari(lapply(srch$partitions, function(p) p[carries]))
  } else {
    module <- .hcm_relabel(.hcm_partition(partition, states), fl$node_flow)
    trial_tab <- data.frame(run = integer(0L), codelength = numeric(0L),
                            n_communities = integer(0L),
                            ari_to_best = numeric(0L), best = logical(0L))
    pair_ari <- NA_real_
  }
  cl <- .hcm_codelength(fl, phys, module)
  one_level <- .hcm_codelength(fl, phys, rep(1L, length(module)))$codelength

  # first-order comparison on the projected physical network
  W1 <- matrix(0, n_phys, n_phys, dimnames = list(phys_names, phys_names))
  proj <- stats::aggregate(fl$flow, by = list(from = phys[fl$from],
                                              to = phys[fl$to]), FUN = sum)
  W1[cbind(proj$from, proj$to)] <- proj$x
  fl1 <- .hcm_flow(W1, teleportation)
  srch1 <- .hcm_search(fl1, seq_len(n_phys), n_phys, trials)
  cl1 <- .hcm_codelength(fl1, seq_len(n_phys), srch1$module)
  one_level1 <- .hcm_codelength(fl1, seq_len(n_phys),
                                rep(1L, n_phys))$codelength

  # tidy tables
  # a memory node is a `node`; the physical node it belongs to is its `state`
  state_tab <- data.frame(node = states, state = phys_label,
                          community = module, flow = fl$node_flow,
                          stringsAsFactors = FALSE)
  k <- max(module)
  pim <- stats::aggregate(fl$node_flow, by = list(state = phys_label,
                                                  community = module),
                          FUN = sum)
  names(pim)[names(pim) == "x"] <- "flow"
  # a state with no link in-flow (reached only by teleportation) carries no
  # physical flow, so it does not make its physical node a module member
  pim <- pim[pim$flow > 0, , drop = FALSE]
  tot <- tapply(pim$flow, pim$state, sum)
  pim$share <- pim$flow / tot[pim$state]
  pim$share[!is.finite(pim$share)] <- 0
  nmod <- table(pim$state)
  pim$n_communities <- as.integer(nmod[pim$state])
  pim <- pim[.ho_order(pim$state, pim$community), , drop = FALSE]
  rownames(pim) <- NULL

  cross <- module[fl$from] != module[fl$to]
  mod_tab <- data.frame(
    community = seq_len(k),
    n_nodes = tabulate(module, nbins = k),
    n_states = vapply(seq_len(k), function(j)
      length(unique(phys_label[module == j])), integer(1L)),
    flow = vapply(seq_len(k), function(j) sum(fl$node_flow[module == j]),
                  numeric(1L)),
    exit_flow = vapply(seq_len(k), function(j)
      sum(fl$flow[cross & module[fl$from] == j]), numeric(1L)),
    enter_flow = vapply(seq_len(k), function(j)
      sum(fl$flow[cross & module[fl$to] == j]), numeric(1L)),
    stringsAsFactors = FALSE)

  fo_tab <- data.frame(state = phys_names, community = srch1$module,
                       flow = fl1$node_flow, stringsAsFactors = FALSE)

  cl_tab <- data.frame(
    model = c("memory", "first_order"),
    codelength = c(cl$codelength, cl1$codelength),
    index_codelength = c(cl$index, cl1$index),
    module_codelength = c(cl$module, cl1$module),
    one_level_codelength = c(one_level, one_level1),
    savings_bits = c(one_level - cl$codelength, one_level1 - cl1$codelength),
    savings_pct = c(.hcm_savings_pct(cl$codelength, one_level),
                    .hcm_savings_pct(cl1$codelength, one_level1)),
    n_communities = c(k, length(unique(srch1$module))),
    stringsAsFactors = FALSE)

  structure(list(
    states = state_tab,
    physical = pim,
    modules = mod_tab,
    trials = trial_tab,
    first_order = fo_tab,
    codelengths = cl_tab,
    trial_pairwise_ari = pair_ari,
    weights = W,
    physical_weights = W1,
    teleportation = teleportation,
    n_trials = if (is.null(partition)) trials else 0L,
    searched = is.null(partition),
    seed = seed
  ), class = "hypergraphs_memory_communities")
}

#' Extract tables from a memory-network community result
#'
#' @param x A `hypergraphs_memory_communities` object.
#' @param ... Must be empty. Unsupported arguments raise a
#'   `hypergraphs_bad_input` condition.
#' @param what Character string specifying the table to return:
#'   \describe{
#'     \item{`"states"` (default)}{One row per memory node, with columns
#'       `node` (the memory node, e.g. `"a -> b"`), `state` (its physical
#'       state, e.g. `b`), `community`, and `flow`.}
#'     \item{`"physical"`}{One row per physical state and community
#'       combination, with columns `state`, `community`,
#'       `flow` (\eqn{\pi_{i \cap m}}), `share` (the proportion of the
#'       state's flow assigned to the community), and `n_communities`
#'       (values greater than 1 indicate overlapping states).}
#'     \item{`"modules"`}{One row per community, with columns `community`,
#'       `n_nodes` (number of memory nodes), `n_states`, `flow`,
#'       `exit_flow`, and `enter_flow`.}
#'     \item{`"trials"`}{One row per search run, with columns `run`,
#'       `codelength`, `n_communities`, `ari_to_best` (the adjusted Rand
#'       index relative to the retained partition), and `best`.}
#'     \item{`"first_order"`}{One row per physical state, with columns
#'       `state`, `community` (its community in the best first-order
#'       partition), and `flow` (its first-order flow).}
#'     \item{`"codelength"`}{One row per model (`memory` and `first_order`),
#'       with columns `codelength`, `index_codelength`,
#'       `module_codelength`, `one_level_codelength`, `savings_bits`,
#'       `savings_pct`, and `n_communities`. When the one-module
#'       codelength is zero, as for a single state, `savings_pct` is
#'       set to zero because no reduction is possible.}
#'   }
#' @param community Integer vector of community identifiers to retain,
#'   or `NULL` to retain all communities. Applies to `"states"`,
#'   `"physical"`, and `"modules"`.
#' @param overlapping Logical. If `TRUE`, retain only physical states
#'   that belong to more than one community. Applies only when
#'   `what = "physical"`. Defaults to `FALSE`.
#' @return A base R data frame with the columns described under `what`.
#' @examples
#' # sequences simulated with four planted communities
#' ring_hon <- hon(ring_sequences, max_order = 2L)
#' comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
#' hg_get(comm, what = "modules")
#' # the states that two communities share
#' hg_get(comm, what = "physical", overlapping = TRUE)
#' @export
hg_get.hypergraphs_memory_communities <- function(
    x, what = c("states", "physical", "modules", "trials", "first_order",
                "codelength"), ...,
    community = NULL, overlapping = FALSE) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_memory_communities`")
  what <- .ho_match_what(what)
  .ho_require(
    "`overlapping` must be TRUE or FALSE" =
      is.logical(overlapping) && length(overlapping) == 1L && !is.na(overlapping)
  )
  if (!is.null(community) &&
      !(is.numeric(community) && all(is.finite(community)) &&
        all(abs(community - round(community)) < sqrt(.Machine$double.eps)))) {
    .hcm_bad_input("`community` must be NULL or whole numbers")
  }
  out <- switch(what,
                states = x$states,
                physical = x$physical,
                modules = x$modules,
                trials = x$trials,
                first_order = x$first_order,
                codelength = x$codelengths)
  if (!is.null(community) && what %in% c("states", "physical", "modules")) {
    out <- out[out$community %in% community, , drop = FALSE]
  }
  if (isTRUE(overlapping) && identical(what, "physical")) {
    out <- out[out$n_communities > 1L, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

#' Print a memory-network community result
#'
#' @param x A `hypergraphs_memory_communities` object.
#' @param n Number of rows of the default table to print. Defaults to `10`.
#' @param ... Ignored.
#' @return The object `x`, invisibly.
#' @examples
#' # sequences simulated with four planted communities
#' ring_hon <- hon(ring_sequences, max_order = 2L)
#' comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
#' print(comm, n = 6)
#' @export
print.hypergraphs_memory_communities <- function(x, n = 10L, ...) {
  cl <- x$codelengths
  mem <- cl[cl$model == "memory", , drop = FALSE]
  fo <- cl[cl$model == "first_order", , drop = FALSE]
  n_over <- length(unique(x$physical$state[x$physical$n_communities > 1L]))
  .ho_cat("Memory-network communities (map equation)\n")
  .ho_cat(sprintf("  Memory nodes: %d | states: %d | communities: %d\n",
                  nrow(x$states), length(unique(x$states$state)),
                  mem$n_communities))
  n_zero <- sum(x$modules$flow <= 0)
  if (n_zero > 0L) {
    .ho_cat(sprintf(paste0("  (%d %s only nodes with zero flow, ",
                           "reached by teleportation alone)\n"), n_zero,
                    if (n_zero == 1L) "community holds" else "communities hold"))
  }
  .ho_cat(sprintf("  States in more than one community: %d\n", n_over))
  .ho_cat(sprintf("  Codelength memory:      %.4f bits (one module %.4f)\n",
                  mem$codelength, mem$one_level_codelength))
  .ho_cat(sprintf(paste0("  Codelength first-order: %.4f bits (one module %.4f; ",
                         "communities: %d)\n"),
                  fo$codelength, fo$one_level_codelength, fo$n_communities))
  if (isTRUE(x$searched)) {
    .ho_cat(sprintf("  Runs: %d (teleportation %.2f, seed %s)\n", x$n_trials,
                    x$teleportation, format(x$seed)))
  } else {
    .ho_cat("  Partition supplied (no memory-network search)\n")
  }
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.hypergraphs_memory_communities <- function(object, ...) .ho_summary(object)

.HCM_PALETTE <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                  "#D55E00", "#CC79A7", "#999999")

.hcm_col <- function(m) .HCM_PALETTE[(m - 1L) %% length(.HCM_PALETTE) + 1L]

.hcm_node_size <- function(f, n = length(f)) {
  top <- if (n > 40L) 3.5 else 7
  0.35 * top + 0.65 * top * sqrt(f / max(f))
}

#' Data for the memory-node view: the community hypergraph of memory nodes
#'
#' Every community is a hyperedge over its memory nodes; a node's size is its
#' flow and its direction the memory node its transitions most often reach.
#' @return list(hypergraph, community, flow, sizes, moves, title, notes,
#'   n_hidden)
#' @noRd
.hcm_state_plot_data <- function(x, show_zero_flow) {
  st <- x$states
  hidden <- if (show_zero_flow) 0L else sum(st$flow <= 0)
  if (!show_zero_flow) st <- st[st$flow > 0, , drop = FALSE]
  st <- st[.ho_order(st$community, st$node), , drop = FALSE]
  mods <- .ho_sort(unique(st$community))
  community_names <- sprintf("Community %d", mods)
  members <- data.frame(node = st$node,
                        community = sprintf("Community %d", st$community),
                        stringsAsFactors = FALSE)
  hg <- hypergraph_membership(members, node = "node", hyperedge = "community")
  counts <- tabulate(match(st$community, mods), nbins = length(mods))
  lone <- mods[counts == 1L]
  community <- stats::setNames(
    factor(community_names, levels = community_names[counts > 1L]),
    community_names)
  sizes <- data.frame(node = st$node, value = st$flow,
                      stringsAsFactors = FALSE)
  W <- x$weights[st$node, st$node, drop = FALSE]
  ij <- which(W > 0, arr.ind = TRUE)
  moves <- data.frame(from = rownames(W)[ij[, 1L]], to = colnames(W)[ij[, 2L]],
                      weight = W[ij], stringsAsFactors = FALSE)
  module_flow <- tapply(st$flow, st$community, sum)
  community_flow <- stats::setNames(
    as.numeric(module_flow[as.character(mods)]), community_names)
  # the memory nodes are placed by the walk's transitions between them, so a
  # community's nodes sit together and communities that exchange flow sit
  # side by side; membership alone would leave disjoint communities as
  # unrelated islands
  linked <- (W > 0 | t(W) > 0) * 1
  diag(linked) <- 0
  xy <- .thg_layout_packed(linked, seed = 1L)
  layout <- data.frame(node = st$node, x = xy[, 1L], y = xy[, 2L],
                       stringsAsFactors = FALSE)
  notes <- c(
    if (length(lone)) {
      alone <- st$node[match(lone, st$community)]
      sprintf("%s: a single memory node, drawn without a pebble.",
              paste(sprintf("Community %d (%s)", lone, alone),
                    collapse = ", "))
    },
    if (hidden > 0L) {
      sprintf("%d memory node%s with no flow not drawn.",
              hidden, if (hidden == 1L) "" else "s")
    }
  )
  list(hypergraph = hg, community = community, flow = community_flow,
       sizes = sizes, moves = moves, layout = layout,
       title = sprintf("%d communit%s of memory nodes", length(mods),
                       if (length(mods) == 1L) "y" else "ies"),
       notes = notes, n_hidden = hidden)
}

#' The physical view as a community hypergraph plus its overlays
#'
#' Every community is a hyperedge over the physical nodes it holds, so a
#' shared physical node is a member of each of its communities' pebbles.
#' @return list(hypergraph, community (factor named by hyperedge), sizes
#'   (node, value = physical flow), flow (community flow, named by
#'   hyperedge), moves (from, to, weight = projected link flow), title, notes (caption lines beyond the size/triangle key))
#' @noRd
.hcm_physical_plot_data <- function(x) {
  ph <- x$physical
  mods <- .ho_sort(unique(ph$community))
  community_names <- sprintf("Community %d", mods)
  members <- data.frame(state = ph$state,
                        community = sprintf("Community %d", ph$community),
                        stringsAsFactors = FALSE)
  hg <- hypergraph_membership(members, node = "state", hyperedge = "community")
  # a community with one physical node has no pebble, so it gets no colour
  # key either (an empty key reads as a missing colour); the caption names it
  counts <- tabulate(match(ph$community, mods), nbins = length(mods))
  lone <- mods[counts == 1L]
  community <- stats::setNames(
    factor(community_names, levels = community_names[counts > 1L]),
    community_names)
  flow <- tapply(ph$flow, ph$state, sum)
  sizes <- data.frame(node = names(flow), value = as.numeric(flow),
                      stringsAsFactors = FALSE)
  W1 <- x$physical_weights
  ij <- which(W1 > 0, arr.ind = TRUE)
  moves <- data.frame(from = rownames(W1)[ij[, 1L]],
                      to = colnames(W1)[ij[, 2L]], weight = W1[ij],
                      stringsAsFactors = FALSE)
  n_mod <- tapply(ph$community, ph$state, length)
  n_shared <- sum(n_mod > 1L)
  n_hidden <- sum(x$states$flow <= 0)
  notes <- c(
    if (length(lone)) {
      alone <- ph$state[match(lone, ph$community)]
      sprintf("%s: a single state, drawn without a pebble.",
              paste(sprintf("Community %d (%s)", lone, alone),
                    collapse = ", "))
    },
    if (n_hidden > 0L) {
      sprintf("%d memory node%s with no flow not drawn.",
              n_hidden, if (n_hidden == 1L) "" else "s")
    }
  )
  # a community's flow: the visit rate of its state nodes, for its title box
  module_flow <- tapply(x$states$flow, x$states$community, sum)
  community_flow <- stats::setNames(
    as.numeric(module_flow[as.character(mods)]), community_names)
  list(hypergraph = hg, community = community, flow = community_flow,
       sizes = sizes, moves = moves,
       title = sprintf("%d communit%s, %d shared state%s",
                       length(mods), if (length(mods) == 1L) "y" else "ies",
                       n_shared, if (n_shared == 1L) "" else "s"),
       notes = notes, n_hidden = n_hidden)
}

# Arguments for cograph::overlay_communities(): the TNA plot of a transition
# network with one blob per community. `type = "network"` draws the network
# of states (the memory network's flow projected onto states, so a state
# shared by communities lies in each of their blobs); `type = "states"` the
# network of memory nodes, placed by the walk's transitions between them.
# Kept apart from the drawing so tests can read what reaches cograph.
.hcm_overlay_args <- function(x, type, show_zero_flow) {
  if (identical(type, "network")) {
    ph <- x$physical
    W <- x$physical_weights
    nodes <- rownames(W)
    flow <- as.numeric(tapply(ph$flow, ph$state, sum)[nodes])
    flow[is.na(flow)] <- 0
    # a state's colour is that of the community holding most of its flow
    main <- vapply(nodes, \(v) {
      rows <- ph[ph$state == v, , drop = FALSE]
      if (!nrow(rows)) return(NA_integer_)
      as.integer(rows$community[which.max(rows$flow)])
    }, integer(1L))
    communities <- split(ph$state, ph$community)
    layout <- "spring"
    edge_labels <- TRUE
    n_hidden <- 0L
    shared <- sum(tapply(ph$community, ph$state, length) > 1L)
    title <- sprintf("%d communit%s, %d shared state%s",
                     length(communities),
                     if (length(communities) == 1L) "y" else "ies",
                     shared, if (shared == 1L) "" else "s")
  } else {
    spec <- .hcm_state_plot_data(x, show_zero_flow)
    st <- x$states
    if (!show_zero_flow) st <- st[st$flow > 0, , drop = FALSE]
    st <- st[.ho_order(st$community, st$node), , drop = FALSE]
    nodes <- st$node
    W <- x$weights[nodes, nodes, drop = FALSE]
    flow <- st$flow
    main <- as.integer(st$community)
    communities <- split(st$node, st$community)
    layout <- as.matrix(spec$layout[match(nodes, spec$layout$node),
                                    c("x", "y")])
    rownames(layout) <- nodes
    edge_labels <- length(nodes) <= 20L
    n_hidden <- spec$n_hidden
    title <- if (n_hidden > 0L) {
      sprintf("%s (%d with no flow not drawn)", spec$title, n_hidden)
    } else {
      spec$title
    }
  }
  # row-normalised: the arrows carry transition probabilities
  totals <- rowSums(W)
  P <- W / ifelse(totals > 0, totals, 1)
  names(communities) <- paste("Community", names(communities))
  community_ids <- as.integer(sub("Community ", "", names(communities)))
  list(args = list(
    x = P, communities = communities, tna_styling = TRUE, directed = TRUE,
    layout = layout,
    blob_colors = .hcm_col(community_ids), blob_alpha = 0.15,
    node_fill = ifelse(is.na(main), "#999999", .hcm_col(main)),
    node_size = if (length(nodes) > 20L) {
      1.4 + 2.6 * sqrt(pmax(flow, 0) / max(flow))
    } else {
      .hcm_node_size(pmax(flow, 1e-12), length(nodes))
    },
    labels = nodes, label_size = if (length(nodes) > 20L) 0.5 else 0.9,
    edge_label_style = if (edge_labels) "estimate" else "none",
    threshold = 0.05, title = title),
    n_hidden = n_hidden)
}

#' Plot memory-network communities
#'
#' Visualize communities at the level of physical states or memory nodes
#' using one of three plot types:
#' \describe{
#'   \item{`type = "physical"` (default)}{Plots the community hypergraph
#'     using [plot.net_hg()]. Each community is represented by a pebble
#'     enclosing its physical states. States belonging to multiple
#'     communities appear within each corresponding pebble. Circles
#'     represent physical states, with areas proportional to their flow.
#'     Each circle has a triangle pointing towards the most likely next
#'     state. Community title boxes display the community flow.}
#'   \item{`type = "network"`}{Plots the physical-state transition network
#'     using [cograph::overlay_communities()]. Directed edges represent
#'     transitions and are labeled with their probabilities. By default,
#'     transitions with probabilities below 0.05 are omitted. Circle areas
#'     are proportional to state flow, and colors from the Okabe-Ito
#'     palette identify the community containing the largest share of each
#'     state's flow. Colored regions enclose the states of each community,
#'     with overlapping regions indicating shared states.}
#'   \item{`type = "states"`}{Plots the memory-node transition network
#'     in the same manner. The layout is based on transitions between
#'     memory nodes, placing nodes from the same community close together.
#'     Memory nodes with zero flow are omitted unless
#'     `show_zero_flow = TRUE`, and the plot title reports the number
#'     omitted. Edge probability labels are suppressed when the network
#'     contains more than 20 nodes.}
#' }
#'
#' Memory nodes with zero flow are reached only through random jumps
#' (see [hg_communities()]). They do not contribute to the flow of their
#' physical states and are never shown in the physical view. Their
#' omission from plots does not affect the tables returned by
#' [hg_get.hypergraphs_memory_communities()].
#'
#' @param x A `hypergraphs_memory_communities` object.
#' @param type Character string specifying the plot type: `"physical"`
#'   (default), `"network"`, or `"states"`.
#' @param show_zero_flow Logical. If `TRUE`, include memory nodes with
#'   zero flow when `type = "states"`. Defaults to `FALSE`.
#' @param ... Named graphical arguments used to override the defaults
#'   for the selected plot type.
#'
#'   **Physical view ([plot.net_hg()])**
#'   \describe{
#'     \item{`layout`}{Layout algorithm: `"bipartite"` (default),
#'       `"circle"`, `"spring"`, or `"fan"`.}
#'     \item{`seed`}{Integer random seed for the layout. Defaults to `1`.}
#'     \item{`label_size`}{Node label size in millimeters. Use `NULL`
#'       to select the size automatically.}
#'     \item{`arrow_style`}{Position of the next-state triangle relative
#'       to the node: `"inside"` (default) or `"outside"`.}
#'     \item{`legend_title`}{Title of the color legend. Defaults to
#'       `"Community"`.}
#'   }
#'
#'   **Network and memory-node views ([cograph::overlay_communities()])**
#'   \describe{
#'     \item{`layout`}{A [cograph::splot()] layout to use instead of the
#'       computed node positions.}
#'     \item{`threshold`}{Minimum edge weight to display. Defaults to
#'       `0.05`.}
#'     \item{`edge_label_style`}{Specify `"estimate"` to label edges with
#'       transition probabilities or `"none"` to omit edge labels.}
#'     \item{`blob_alpha`}{Opacity of the colored community regions.
#'       Defaults to `0.15`.}
#'   }
#' @return For `type = "physical"`, a ggplot object that can be printed
#'   to display the plot. For `type = "network"` and `type = "states"`,
#'   the object `x`, invisibly. These two views are drawn using base
#'   graphics through cograph.
#' @section Conditions:
#' A `hypergraphs_bad_input` condition is raised by [plot.net_hg()] if
#' it rejects an argument supplied through `...`.
#' @examples
#' # sequences simulated with four planted communities
#' ring_hon <- hon(ring_sequences, max_order = 2L)
#' comm <- hg_communities(ring_hon, trials = 2L, seed = 1)
#' plot(comm)
#' plot(comm, type = "network")
#' plot(comm, type = "states")
#' @export
plot.hypergraphs_memory_communities <- function(x,
                                     type = c("physical", "network",
                                              "states"),
                                     show_zero_flow = FALSE, ...) {
  type <- match.arg(type)
  .ho_require("`show_zero_flow` must be TRUE or FALSE" =
              is.logical(show_zero_flow) && length(show_zero_flow) == 1L &&
              !is.na(show_zero_flow))
  dots <- list(...)
  if (!identical(type, "physical")) {
    spec <- .hcm_overlay_args(x, type, show_zero_flow)
    args <- spec$args
    args[names(dots)] <- dots
    do.call(cograph::overlay_communities, args)
    return(invisible(x))
  }
  spec <- .hcm_physical_plot_data(x)
  # a title box per community with its flow; plot.net_hg() puts the
  # legends below and halos the labels
  args <- list(x = spec$hypergraph,
               color_by = spec$community, legend_title = "Community",
               titles = spec$flow, unit = "flow",
               node_sizes = spec$sizes, direction = spec$moves,
               arrow_style = "inside", size_title = "flow of the state",
               title_gap = 0.14)
  args[names(dots)] <- dots
  p <- do.call(plot.net_hg, args)
  # the key one sentence to a line, then the notes, left-aligned under the
  # whole plot: one long line is wider than the figure
  p + ggplot2::labs(
    title = spec$title,
    caption = paste(c(
      "Circle area: the flow of the state, summed over its memory nodes.",
      "Triangle: points to the state the walk most often moves to next.",
      spec$notes), collapse = "\n")
  ) + ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0),
                     plot.caption.position = "plot")
}
