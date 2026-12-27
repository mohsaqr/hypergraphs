# Induced Y/T/O motifs for 3-uniform hypergraphs, with the detailed
# configuration MCMC used by HypergraphX 1.5 in the paper's oracle code.

.thg_unique_edges <- function(hg) {
  b <- hg$incidence != 0
  edges <- lapply(seq_len(ncol(b)), function(j) .ho_sort(which(b[, j])))
  signatures <- vapply(edges, paste, collapse = ",", character(1L))
  edges[!duplicated(signatures)]
}

.thg_yto_counts <- function(edges) {
  if (length(edges) < 2L) return(c(Y = 0L, T = 0L, O = 0L))
  # Pairs of 3-edges sharing exactly two nodes, found from the overlap
  # matrix of the incidence rather than by comparing every pair in R.
  node_ids <- .ho_sort(unique(unlist(edges, use.names = FALSE)))
  incidence <- Matrix::sparseMatrix(
    i = match(unlist(edges, use.names = FALSE), node_ids),
    j = rep.int(seq_along(edges), lengths(edges)),
    x = 1, dims = c(length(node_ids), length(edges))
  )
  overlap <- methods::as(Matrix::crossprod(incidence), "TsparseMatrix")
  keep <- overlap@i < overlap@j & overlap@x == 2
  if (!any(keep)) return(c(Y = 0L, T = 0L, O = 0L))
  first <- overlap@i[keep] + 1L
  second <- overlap@j[keep] + 1L
  four_sets <- vapply(seq_along(first), function(k) {
    union_nodes <- .ho_sort(union(edges[[first[k]]], edges[[second[k]]]))
    if (length(union_nodes) == 4L) paste(union_nodes, collapse = ",") else NA_character_
  }, character(1L))
  four_sets <- four_sets[!is.na(four_sets)]
  if (!length(four_sets)) return(c(Y = 0L, T = 0L, O = 0L))
  pair_count <- as.integer(table(four_sets))
  # A four-node set containing k distinct 3-edges generates choose(k, 2)
  # overlapping pairs: 1, 3, and 6 identify the induced Y, T, and O motifs.
  c(Y = sum(pair_count == 1L),
    T = sum(pair_count == 3L),
    O = sum(pair_count == 6L))
}

.thg_configuration_mcmc <- function(edges, steps = 10L * length(edges),
                                    collapse = TRUE) {
  if (length(edges) < 2L || steps < 1L) return(edges)
  current <- lapply(edges, .ho_sort)
  sizes <- lengths(current)
  for (step in seq_len(steps)) {
    # HypergraphX draws two edge positions independently, so a self-pair is
    # permitted (and is simply a no-op after reshuffling).
    ij <- sample.int(length(current), 2L, replace = TRUE)
    while (sizes[ij[1L]] != sizes[ij[2L]]) {
      ij <- sample.int(length(current), 2L, replace = TRUE)
    }
    f1 <- current[[ij[1L]]]
    f2 <- current[[ij[2L]]]
    common <- intersect(f1, f2)
    pool <- c(setdiff(f1, common), setdiff(f2, common))
    g1 <- common
    g2 <- common
    # Match HypergraphX 1.5's capacity-constrained sequence of fair coins,
    # including its original pool order, rather than sampling a subset.
    for (v in pool) {
      if (length(g1) < length(f1) && length(g2) < length(f2)) {
        if (stats::runif(1L) < 0.5) g1 <- c(g1, v) else g2 <- c(g2, v)
      } else if (length(g1) < length(f1)) {
        g1 <- c(g1, v)
      } else {
        g2 <- c(g2, v)
      }
    }
    g1 <- .ho_sort(g1)
    g2 <- .ho_sort(g2)
    current[[ij[1L]]] <- g1
    current[[ij[2L]]] <- g2
  }
  if (!collapse) return(current)
  signatures <- vapply(current, paste, collapse = ",", character(1L))
  current[!duplicated(signatures)]
}

#' Hypergraph motif counts and configuration model tests
#'
#' Counts the Y, T and O induced four-node motifs in a simple 3-uniform
#' hypergraph. Of the four possible three-node hyperedges on a set of
#' four nodes, motif Y contains two, motif T contains three and motif O
#' contains all four.
#'
#' Identical hyperedges are collapsed before counting motifs, consistent
#' with HypergraphX 1.5. The configuration null model repeatedly
#' reshuffles pairs of equal-sized hyperedges, preserving all node degrees
#' and hyperedge sizes before duplicate hyperedges are collapsed.
#'
#' @param hg A 3-uniform `net_hg` object or a [hypergraph_temporal()]
#'   object.
#' @param n Number of configuration model draws. The original analysis
#'   used 1000 draws. For `print()`, the number of rows of the test
#'   table to display (default `10`).
#' @param seed A single whole number specifying the random seed for the
#'   null model draws, or `NULL` (default) to use the current random
#'   number stream. The caller's random number generator state is restored
#'   on exit. For temporal input, snapshot `i` uses `seed + i - 1` when
#'   a seed is supplied. Invalid values raise `hypergraphs_bad_input`.
#' @param what For `hg_motifs()`, the output to return: `"test"`
#'   (default) for observed counts and null model summaries, `"counts"`
#'   for observed counts only, or `"draws"` for all null model counts.
#'   For a fitted test, [hg_get()] accepts `"test"` (default) or
#'   `"draws"`.
#' @param alternative Alternative hypothesis for the empirical permutation
#'   test: `"two_sided"` (default), `"greater"` or `"less"`.
#' @inheritParams hg_snapshots
#' @param snapshot_mode For temporal input, use memberships active within
#'   each window (`"active"`, default) or include earlier memberships
#'   (`"cumulative"`). The arguments `start`, `end`, `step`, `window`
#'   and `at` are interpreted as in [hg_snapshots()]. Omit the time
#'   arguments for a static hypergraph.
#' @return A tidy data frame. The test table contains one row per motif
#'   with the following columns:
#'   \describe{
#'     \item{`motif`}{Motif type.}
#'     \item{`count`}{Observed motif count.}
#'     \item{`expected`}{Mean motif count under the null model.}
#'     \item{`null_sd`}{Standard deviation of the null model counts.}
#'     \item{`z`}{Standardized difference between the observed and
#'       expected counts.}
#'     \item{`p_value`}{Empirical permutation p-value.}
#'     \item{`delta`}{Relative motif abundance.}
#'     \item{`normalized_delta`}{Normalized relative abundance, as used
#'       in the HypergraphX motif profile.}
#'     \item{`n_null`}{Number of null model draws.}
#'     \item{`method`}{Test method.}
#'   }
#'   For temporal input, an additional leading column, `time`, gives the
#'   snapshot time as a date for a calendar hypergraph or as a numeric
#'   time value otherwise.
#' @examples
#' dat <- data.frame(
#'   member = c(1, 2, 3, 1, 2, 4), edge = rep(c("e1", "e2"), each = 3)
#' )
#' h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
#' hg_motifs(h, what = "counts")
#' @export
hg_motifs <- function(hg, n = 1000L, seed = NULL,
                      what = c("test", "counts", "draws"),
                      alternative = c("two_sided", "greater", "less"),
                      start = NULL, end = NULL, step = NULL, window = NULL,
                      at = NULL, snapshot_mode = c("active", "cumulative"),
                      multiedges = TRUE) {
  what <- .ho_match_what(what)
  alternative <- match.arg(alternative)
  .thg_check_seed(seed)
  snapshot_mode <- .thg_check_mode(snapshot_mode, "hg_motifs", "snapshot_mode")
  if (inherits(hg, "net_temporal_hypergraph")) {
    snaps <- hg_snapshots(hg, start = start, end = end, step = step,
                                  window = window, at = at, mode = snapshot_mode,
                                  multiedges = multiedges)
    # every snapshot's seed is checked before the first null model is drawn
    .ho_check_seed(seed, length(snaps))
    rows <- lapply(seq_along(snaps), function(i) {
      ans <- hg_motifs(
        snaps[[i]], n = n,
        seed = if (is.null(seed)) NULL else .ho_run_seed(seed, i),
        what = what, alternative = alternative
      )
      data.frame(time = .thg_snapshot_time(snaps, i), ans, row.names = NULL,
                 stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    return(out)
  }
  .thg_check_hg(hg)
  edges <- .thg_unique_edges(hg)
  if (length(edges) && any(lengths(edges) != 3L)) {
    .thg_bad_input("Y/T/O motifs require a 3-uniform hypergraph")
  }
  observed <- .thg_yto_counts(edges)
  if (identical(what, "counts")) {
    return(data.frame(motif = names(observed), count = as.integer(observed),
                      row.names = NULL))
  }
  # shared validator: also refuses values beyond the integer range, which
  # as.integer() would turn into NA
  n <- .ho_check_count(n, "n", min = 2)

  if (!is.null(seed)) .ho_local_seed(seed)

  null <- vapply(seq_len(n), function(i) {
    .thg_yto_counts(.thg_configuration_mcmc(edges))
  }, numeric(3L))
  rownames(null) <- names(observed)
  if (identical(what, "draws")) {
    return(data.frame(
      run = rep(seq_len(n), each = 3L), motif = rep(names(observed), n),
      count = as.numeric(null), row.names = NULL
    ))
  }

  null_mean <- rowMeans(null)
  null_sd <- sqrt(rowMeans((null - null_mean)^2))
  z <- ifelse(null_sd > 0, (observed - null_mean) / null_sd, NA_real_)
  extreme <- vapply(seq_along(observed), function(i) {
    switch(alternative,
      two_sided = sum(abs(null[i, ] - null_mean[i]) >=
                        abs(observed[i] - null_mean[i]) - sqrt(.Machine$double.eps)),
      greater = sum(null[i, ] >= observed[i]),
      less = sum(null[i, ] <= observed[i])
    )
  }, integer(1L))
  delta <- (observed - null_mean) / (observed + null_mean + 4)
  delta_norm <- sqrt(sum(delta^2))
  normalized_delta <- if (delta_norm > 0) delta / delta_norm else rep(0, 3L)
  out <- data.frame(
    motif = names(observed), count = as.integer(observed),
    expected = as.numeric(null_mean), null_sd = as.numeric(null_sd),
    z = as.numeric(z), p_value = (1 + extreme) / (n + 1),
    delta = as.numeric(delta), normalized_delta = as.numeric(normalized_delta),
    n_null = n, method = "configuration_mcmc", row.names = NULL
  )
  attr(out, "draws") <- data.frame(
    run = rep(seq_len(n), each = 3L), motif = rep(names(observed), n),
    count = as.numeric(null), row.names = NULL
  )
  class(out) <- c("hypergraphs_motifs", "data.frame")
  out
}

#' @rdname hg_motifs
#' @param x A `hypergraphs_motifs` test table.
#' @param ... Additional arguments. Must be empty for [hg_get()];
#'   unknown arguments raise `hypergraphs_bad_input`. Ignored by the
#'   other methods documented on this page.
#' @return For `hg_get()`, a base data frame containing either the test
#'   table (`what = "test"`) or all null model counts (`what = "draws"`),
#'   with columns `run`, `motif` and `count` in the latter case.
#' @export
hg_get.hypergraphs_motifs <- function(x, what = c("test", "draws"), ...) {
  .ho_no_dots(..., .for = "hg_get() on a `hypergraphs_motifs`")
  what <- .ho_match_what(what)
  if (identical(what, "draws")) return(attr(x, "draws"))
  attr(x, "draws") <- NULL
  class(x) <- "data.frame"
  x
}

#' @rdname hg_motifs
#' @return For `print()`, `x`, invisibly.
#' @export
print.hypergraphs_motifs <- function(x, n = 10L, ...) {
  .ho_cat(sprintf("Y/T/O motif census against %d configuration-model draws\n",
                  x$n_null[[1L]]))
  .ho_print_table(x, n)
  invisible(x)
}

#' @rdname result-summary
#' @export
summary.hypergraphs_motifs <- function(object, ...) .ho_summary(object)

#' @rdname hg_motifs
#' @param motif Which motif's null distribution to draw: `"Y"` (default),
#'   `"T"` or `"O"`.
#' @return For `plot`, a ggplot object: the null distribution of the motif
#'   count as a histogram with the observed count as a vertical line and the
#'   z-score annotated (the paper's Figure 7).
#' @export
plot.hypergraphs_motifs <- function(x, motif = c("Y", "T", "O"), ...) {
  motif <- match.arg(motif)
  draws <- hg_get(x, what = "draws")
  test <- hg_get(x)
  null <- draws[draws$motif == motif, , drop = FALSE]
  row <- test[test$motif == motif, , drop = FALSE]
  label <- sprintf("observed = %d\nz = %.2f", row$count, row$z)
  ggplot2::ggplot(null, ggplot2::aes(x = .data$count)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(.data$count) / nrow(null)),
                            bins = 30, fill = "#999999", colour = "white") +
    ggplot2::geom_vline(xintercept = row$count, colour = .thg_okabe_ito[[5L]],
                        linewidth = 1) +
    ggplot2::annotate("text", x = row$count, y = Inf, label = label,
                      hjust = 1.1, vjust = 1.5, size = 3.5) +
    ggplot2::labs(x = sprintf("count of motif %s", motif),
                  y = "probability under the null") +
    ggplot2::theme_minimal(base_size = 12)
}
