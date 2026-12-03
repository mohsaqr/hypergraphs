# Build a k-nearest-neighbor hypergraph from embeddings

Every row of `embeddings` becomes one hyperedge containing the row
itself and its `k` nearest neighbors by cosine similarity (ties broken
deterministically by row name). With `weight = "cosine"` the incidence
entries are the similarities to the hyperedge's center (1 for the center
itself); `weight = "binary"` gives the unweighted membership hypergraph
(the `HyperG::knn_hypergraph()` construction, which this generalizes).

## Usage

``` r
knn_hypergraph(embeddings, k, weight = c("cosine", "binary"))
```

## Arguments

- embeddings:

  Numeric matrix, one row per item, with unique non-empty rownames (the
  item IDs). Finite values only, none missing; no all-zero rows.

- k:

  Number of neighbors per hyperedge, one whole number between 1 and
  `nrow(embeddings) - 1`; a fraction is refused, not truncated.

- weight:

  `"cosine"` (default) or `"binary"`.

## Value

A `net_hg` (from
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md))
with one hyperedge per item, each of size `k + 1`, plus a `knn` field
recording `k` and the weighting. Accepted by
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
and
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).

## Details

Cosine similarity and Euclidean distance order neighbors identically on
L2-normalized embeddings, so normalized encoder output (the default of
[`sbert::encode()`](https://sonsoles.me/sbert/reference/encode.html))
gives the conventional kNN structure.

## Conditions

Raises `hypergraphs_bad_input` for broken contracts, and
`hypergraphs_nonpositive_similarity` when `weight = "cosine"` selects a
neighbor with similarity \<= 0 – a non-positive incidence weight would
invalidate the random-walk machinery downstream; use `weight = "binary"`
or a smaller `k` instead.

## References

Feng, Y., You, H., Zhang, Z., Ji, R., & Gao, Y. (2019). Hypergraph
neural networks. *Proceedings of the AAAI Conference on Artificial
Intelligence*, 33(01), 3558-3565.
[doi:10.1609/aaai.v33i01.33013558](https://doi.org/10.1609/aaai.v33i01.33013558)

## Examples

``` r
set.seed(1)
emb <- matrix(rnorm(20, mean = 3), nrow = 5,
              dimnames = list(paste0("doc_", 1:5), NULL))
hg <- knn_hypergraph(emb, k = 2)
hg_measures(hg, what = "edges")
#>    edge size
#> 1 doc_1    3
#> 2 doc_2    3
#> 3 doc_3    3
#> 4 doc_4    3
#> 5 doc_5    3
```
