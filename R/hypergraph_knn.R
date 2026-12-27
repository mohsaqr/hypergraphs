# kNN embedding hypergraph: each item and its k nearest neighbors in an
# embedding space form one hyperedge, weighted by cosine similarity. The
# tier-3 -> tier-2 bridge: contrastive embeddings feed the explicit spectral
# machinery instead of a black-box UMAP+HDBSCAN pipeline.

#' Construct a k-nearest-neighbor hypergraph from embeddings
#'
#' Constructs one hyperedge for each row of an embedding matrix.
#' Each hyperedge contains its central item and the `k` items most
#' similar to it, as measured by cosine similarity. Ties are resolved
#' deterministically by row name.
#'
#' With `weight = "cosine"`, each incidence entry is the cosine
#' similarity between the corresponding item and the central item of
#' the hyperedge. The central item has an incidence weight of 1.
#' With `weight = "binary"`, all incidence weights are 1, producing
#' the unweighted construction used by `HyperG::knn_hypergraph()`.
#'
#' Cosine similarity and Euclidean distance produce the same nearest-neighbor
#' ordering for L2-normalized embeddings. Normalized encoder output, such
#' as that returned by default by `sbert::encode()`, therefore produces
#' the conventional k-nearest-neighbor structure.
#'
#' @param embeddings A numeric matrix with one row per item and unique,
#'   non-empty row names identifying the items. All entries must be
#'   finite and non-missing. Rows consisting entirely of zeros are not
#'   allowed.
#' @param k Number of nearest neighbors to include in each hyperedge.
#'   Must be a single whole number between 1 and
#'   `nrow(embeddings) - 1`, inclusive. Non-integer values are rejected
#'   rather than truncated.
#' @param weight Incidence weighting method. Either `"cosine"` (the
#'   default) for cosine similarity weights or `"binary"` for unit
#'   weights.
#'
#' @return A `net_hg` object constructed using
#'   [hypergraph_membership()], with one hyperedge per item and
#'   exactly `k + 1` nodes per hyperedge. The additional `knn` field
#'   records the number of neighbors and the weighting method.
#'   The returned object can be used with [hg_measures()],
#'   [hg_centrality()], [hg_cluster()], and [hg_classify()].
#'
#' @section Conditions:
#' An error of class `hypergraphs_bad_input` is raised if an argument
#' does not satisfy the input requirements.
#'
#' An error of class `hypergraphs_nonpositive_similarity` is raised
#' if `weight = "cosine"` and any selected neighbor has a cosine
#' similarity less than or equal to zero. Non-positive incidence
#' weights are incompatible with subsequent random-walk calculations.
#' Use `weight = "binary"` or reduce `k` instead.
#'
#' @examples
#' set.seed(1)
#' emb <- matrix(rnorm(20, mean = 3), nrow = 5,
#'               dimnames = list(paste0("doc_", 1:5), NULL))
#' hg <- knn_hypergraph(emb, k = 2)
#' hg_measures(hg, what = "edges")
#' @export
knn_hypergraph <- function(embeddings, k, weight = c("cosine", "binary")) {
  weight <- match.arg(weight)
  if (!is.matrix(embeddings) || !is.numeric(embeddings)) {
    .ho_input_error("`embeddings` must be a numeric matrix")
  }
  if (nrow(embeddings) < 2L || ncol(embeddings) < 1L) {
    .ho_input_error("`embeddings` must have at least two rows and one column")
  }
  if (anyNA(embeddings) || any(!is.finite(embeddings))) {
    .ho_input_error("`embeddings` must hold finite values, with none missing")
  }
  k <- .ho_check_count(k, "k", min = 1, max = nrow(embeddings) - 1L)
  ids <- rownames(embeddings)
  if (is.null(ids) || anyNA(ids) || anyDuplicated(ids) > 0L ||
      !all(nzchar(ids))) {
    stop(errorCondition(
      "`embeddings` must carry unique, non-empty rownames (the item IDs)",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  # Cosine depends on direction, even for very small non-zero vectors.
  # Scale before squaring to avoid both underflow and overflow of the norm.
  largest <- apply(abs(embeddings), 1L, max)
  if (any(largest == 0)) {
    stop(errorCondition(
      "`embeddings` contains all-zero rows; cosine similarity is undefined",
      class = "hypergraphs_bad_input", call = NULL
    ))
  }
  embeddings <- embeddings / largest
  norms <- sqrt(rowSums(embeddings^2))

  sims <- tcrossprod(embeddings / norms)
  diag(sims) <- 1

  # k+1 members per edge: the center plus its k most similar rows,
  # similarity descending, ties broken by ID for determinism.
  members <- lapply(seq_len(nrow(sims)), \(i) {
    ranked <- .ho_order(-sims[i, ], ids)
    c(i, ranked[ranked != i][seq_len(k)])
  })
  member_idx <- unlist(members, use.names = FALSE)
  center_idx <- rep(seq_along(ids), each = k + 1L)
  w <- if (identical(weight, "cosine")) {
    sims[cbind(center_idx, member_idx)]
  } else {
    rep(1, length(member_idx))
  }
  if (any(w <= 0)) {
    stop(errorCondition(
      paste(
        "a selected neighbor has cosine similarity <= 0, which would put a",
        "non-positive weight in the incidence; use weight = \"binary\" or a",
        "smaller `k`"
      ),
      class = "hypergraphs_nonpositive_similarity", call = NULL
    ))
  }

  long <- data.frame(
    item = ids[member_idx],
    edge = ids[center_idx],
    w = w
  )
  hg <- hypergraph_membership(long, node = "item", hyperedge = "edge",
                                    weight = "w")
  hg$knn <- list(k = as.integer(k), weight = weight)
  hg
}
