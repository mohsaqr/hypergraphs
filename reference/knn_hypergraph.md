# Construct a k-nearest-neighbor hypergraph from embeddings

Constructs one hyperedge for each row of an embedding matrix. Each
hyperedge contains its central item and the `k` items most similar to
it, as measured by cosine similarity. Ties are resolved
deterministically by row name.

## Usage

``` r
knn_hypergraph(embeddings, k, weight = c("cosine", "binary"))
```

## Arguments

- embeddings:

  A numeric matrix with one row per item and unique, non-empty row names
  identifying the items. All entries must be finite and non-missing.
  Rows consisting entirely of zeros are not allowed.

- k:

  Number of nearest neighbors to include in each hyperedge. Must be a
  single whole number between 1 and `nrow(embeddings) - 1`, inclusive.
  Non-integer values are rejected rather than truncated.

- weight:

  Incidence weighting method. Either `"cosine"` (the default) for cosine
  similarity weights or `"binary"` for unit weights.

## Value

A `net_hg` object constructed using
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
with one hyperedge per item and exactly `k + 1` nodes per hyperedge. The
additional `knn` field records the number of neighbors and the weighting
method. The returned object can be used with
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md),
and
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md).

## Details

With `weight = "cosine"`, each incidence entry is the cosine similarity
between the corresponding item and the central item of the hyperedge.
The central item has an incidence weight of 1. With `weight = "binary"`,
all incidence weights are 1, producing the unweighted construction used
by `HyperG::knn_hypergraph()`.

Cosine similarity and Euclidean distance produce the same
nearest-neighbor ordering for L2-normalized embeddings. Normalized
encoder output, such as that returned by default by
[`sbert::encode()`](https://sonsoles.me/sbert/reference/encode.html),
therefore produces the conventional k-nearest-neighbor structure.

## Conditions

An error of class `hypergraphs_bad_input` is raised if an argument does
not satisfy the input requirements.

An error of class `hypergraphs_nonpositive_similarity` is raised if
`weight = "cosine"` and any selected neighbor has a cosine similarity
less than or equal to zero. Non-positive incidence weights are
incompatible with subsequent random-walk calculations. Use
`weight = "binary"` or reduce `k` instead.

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
