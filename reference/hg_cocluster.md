# Joint clustering of nodes and hyperedges

Partitions the nodes and hyperedges of a hypergraph simultaneously using
spectral co-clustering. For a document-word hypergraph, each co-cluster
consists of a set of documents and a set of words that characterise
them.

## Usage

``` r
hg_cocluster(
  hg,
  k,
  seed = NULL,
  nstart = 25L,
  what = c("clusters", "embedding"),
  role = c("all", "node", "hyperedge")
)
```

## Arguments

- hg:

  A hypergraph of class `net_hg`, such as one created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).
  All nodes and hyperedges must be non-empty.

- k:

  Number of co-clusters. An integer greater than or equal to 2.

- seed:

  A single integer specifying the random seed for k-means. If supplied,
  the caller's random number generator state is restored on exit. The
  default, `NULL`, uses the current random number stream.

- nstart:

  Number of random starts for k-means. Defaults to `25L`.

- what:

  Character string specifying the output: `"clusters"` (default) for
  cluster assignments only, or `"embedding"` for cluster assignments and
  embedding coordinates.

- role:

  Character string specifying which rows to return: `"all"` (default)
  for both nodes and hyperedges, `"node"` for nodes (documents in a
  document-word hypergraph), or `"hyperedge"` for hyperedges (words in a
  document-word hypergraph).

## Value

A base `data.frame` with one row per node followed by one row per
hyperedge, subject to filtering by `role`. The columns are:

- `node`:

  Node or hyperedge name.

- `role`:

  Either `"node"` or `"hyperedge"`.

- `cluster`:

  Cluster label (`"Cluster 1"`, `"Cluster 2"`, etc.), numbered in order
  of first appearance.

If `what = "embedding"`, the data frame also contains the embedding
coordinates in columns `dim1`, ..., `dimL`.

An error of class `hypergraphs_bad_input` is raised if:

- `k` is not a whole number between 2 and the total number of nodes and
  hyperedges.

- The incidence matrix has fewer than \\\ell + 1\\ singular pairs. For
  an \\m \times n\\ incidence matrix, this requires \\\ell + 1 \le
  \min(m, n)\\, or equivalently \\k \le 2^{\min(m, n) - 1}\\.

- The embedding contains fewer than `k` distinct rows.

- The hypergraph contains an empty node or hyperedge, for which the
  normalisation is undefined because its degree is zero.

## Details

Let \\A\\ be the incidence matrix, with nodes as rows, hyperedges as
columns and entries given by the stored incidence weights (counts or
tf-idf weights for a
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)).
Let \\D_1\\ and \\D_2\\ be the diagonal matrices of row and column sums,
respectively. The normalised incidence matrix \\A_n = D_1^{-1/2} A
D_2^{-1/2}\\ is decomposed using singular value decomposition (SVD).

After discarding the leading singular pair, the next \\\ell = \lceil
\log_2 k \rceil\\ left and right singular vectors, collected in matrices
\\U\\ and \\V\\, define the joint embedding \\Z = \[D_1^{-1/2} U;\\
D_2^{-1/2} V\]\\. The embedding contains one row per node and one row
per hyperedge. K-means clustering of these rows produces `k`
co-clusters.

For a binary incidence matrix with unit hyperedge weights, the node
embedding spans the same space as the hypergraph Laplacian eigenvectors
used by
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md):
the squared singular values equal one minus the corresponding Laplacian
eigenvalues. Co-clustering therefore extends the same spectral partition
to both sides of the bipartite graph. With other weights, the two
methods differ because the Laplacian uses only the binary incidence
pattern.

A co-cluster may contain only nodes or only hyperedges.

## Identified partitions

The leading singular pair is discarded and the next \\\ell = \lceil
\log_2 k \rceil\\ pairs are used for clustering. The resulting spectral
subspace is uniquely determined only if the retained singular values are
separated from the discarded ones.

A disconnected hypergraph has a leading singular value of 1 for each
connected component. Likewise, a tie between the last retained singular
value and the first subsequent discarded value allows rotations between
the corresponding singular vectors. In either case, the resulting
partition depends on the SVD routine. A warning of class
`hypergraphs_tied_spectrum` identifies the tied singular values.

For disconnected hypergraphs, cluster each connected component
separately.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
hg_cocluster(hg, k = 2, seed = 1)
#>           node      role   cluster
#> 1    cooking_1      node Cluster 1
#> 2    cooking_2      node Cluster 1
#> 3      space_1      node Cluster 2
#> 4      space_2      node Cluster 2
#> 5        aimed hyperedge Cluster 2
#> 6  astronomers hyperedge Cluster 2
#> 7      carrots hyperedge Cluster 1
#> 8         cold hyperedge Cluster 1
#> 9      distant hyperedge Cluster 2
#> 10      galaxy hyperedge Cluster 2
#> 11       needs hyperedge Cluster 1
#> 12       night hyperedge Cluster 2
#> 13      onions hyperedge Cluster 1
#> 14      recipe hyperedge Cluster 1
#> 15    revealed hyperedge Cluster 2
#> 16        salt hyperedge Cluster 1
#> 17      simmer hyperedge Cluster 1
#> 18        soup hyperedge Cluster 1
#> 19       stars hyperedge Cluster 2
#> 20   telescope hyperedge Cluster 2
hg_cocluster(hg, k = 2, seed = 1, role = "hyperedge")
#>           node      role   cluster
#> 1        aimed hyperedge Cluster 2
#> 2  astronomers hyperedge Cluster 2
#> 3      carrots hyperedge Cluster 1
#> 4         cold hyperedge Cluster 1
#> 5      distant hyperedge Cluster 2
#> 6       galaxy hyperedge Cluster 2
#> 7        needs hyperedge Cluster 1
#> 8        night hyperedge Cluster 2
#> 9       onions hyperedge Cluster 1
#> 10      recipe hyperedge Cluster 1
#> 11    revealed hyperedge Cluster 2
#> 12        salt hyperedge Cluster 1
#> 13      simmer hyperedge Cluster 1
#> 14        soup hyperedge Cluster 1
#> 15       stars hyperedge Cluster 2
#> 16   telescope hyperedge Cluster 2
```
