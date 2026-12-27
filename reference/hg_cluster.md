# Cluster hypergraph vertices

Partitions the vertices of a hypergraph into `k` clusters using one of
two representative-digraph clustering algorithms: spectral clustering
(RDC-Spec) or symmetric non-negative matrix factorization (RDC-Sym).

## Usage

``` r
hg_cluster(
  hg,
  k,
  type = c("zhou", "random_walk"),
  edge_weights = NULL,
  seed = NULL,
  nstart = 25L,
  what = c("clusters", "embedding", "eigenvalues", "membership"),
  n = Inf,
  algorithm = c("spectral", "symnmf"),
  max_iter = 5000L,
  tol = 1e-06,
  parallel = FALSE,
  n_cores = 2L
)
```

## Arguments

- hg:

  A hypergraph created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
  or another hypergraphs `net_hg` object.

- k:

  Number of clusters. Must be specified explicitly, as there is no
  universally appropriate default.

- type:

  Type of Laplacian, as in
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md):
  `"zhou"` or `"random_walk"`.

- edge_weights:

  A positive number or a vector of positive numbers with one value per
  hyperedge. If `NULL` (default),
  [`hg_laplacian()`](https://pak.dynasite.org/hypergraphs/reference/hg_laplacian.md)
  uses window counts where available, and otherwise uses unit weights
  for `"zhou"` or dispersion-based weights for `"random_walk"`. For
  document hypergraphs created with `weight = "tfidf"`, use `"idf"` to
  reduce the contribution of words shared by many documents.

- seed:

  Random seed passed to the selected solver. Specify a value to obtain a
  reproducible partition.

- nstart:

  Number of independent solver initializations. Defaults to `25L`.

- what:

  Character string specifying the result to return:

  `"clusters"`

  :   The cluster assignment of each vertex (default).

  `"embedding"`

  :   The cluster assignments, the row-normalized spectral embedding
      used by k-means (`dim1` through `dimk`), and the stationary weight
      `pi`. The embedding coordinates can be used to visualize the
      corpus.

  `"eigenvalues"`

  :   The Laplacian eigenvalues in ascending order. Dense eigensolvers
      compute all `n` eigenvalues, where `n` is the number of vertices.
      The sparse eigensolver computes the smallest `min(k + 1, n - 1)`
      eigenvalues.

  `"membership"`

  :   Available only when `algorithm = "symnmf"`. Returns the graded
      membership of each vertex in every cluster, obtained by
      normalizing each row of the non-negative factor to sum to one.

- n:

  Maximum number of eigenvalues to return when `what = "eigenvalues"`,
  starting with the smallest. Defaults to `Inf`, which returns all
  available eigenvalues. The full spectrum contains one eigenvalue per
  vertex, but the smallest eigenvalues are typically sufficient to
  identify spectral gaps relevant to clustering. Ignored for other
  values of `what`.

- algorithm:

  Character string specifying the clustering algorithm: `"spectral"`
  (default; RDC-Spec) or `"symnmf"` (RDC-Sym).

- max_iter:

  Maximum number of multiplicative-update iterations when
  `algorithm = "symnmf"`.

- tol:

  Relative tolerance for the objective function when
  `algorithm = "symnmf"`.

- parallel:

  Logical. When `algorithm = "symnmf"`, run the `nstart` initializations
  in parallel using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html).
  Defaults to `FALSE`. On Windows, the initializations are run
  sequentially. Initial factors are generated in order before execution,
  ensuring that parallel and sequential execution produce the same
  result. Supplying `parallel` or `n_cores` when
  `algorithm = "spectral"` raises a `hypergraphs_bad_input` error.

- n_cores:

  Number of cores to use when `parallel = TRUE`. Defaults to 2.

## Value

A base `data.frame` with columns depending on `what`:

- `"clusters"`:

  One row per vertex, with columns `node` and `cluster`.

- `"embedding"`:

  One row per vertex, with columns `node`, `cluster`, `pi`, and `dim1`
  through `dimk`.

- `"eigenvalues"`:

  One row per eigenvalue, with columns `index`, `value` (in ascending
  order), and `gap`. The gap is the difference between the current and
  next eigenvalue, with `NA` in the last row. Large gaps indicate
  potential cluster counts supported by the hypergraph structure.

- `"membership"`:

  One row per vertex and cluster, with columns `node`, `cluster`, and
  `membership`. Membership values sum to one across the clusters of each
  vertex. The cluster with the largest membership corresponds to the
  assignment returned by `what = "clusters"`.

## Details

With `algorithm = "spectral"`, the eigenvectors corresponding to the `k`
smallest Laplacian eigenvalues are row-normalized and clustered using
k-means. With `algorithm = "symnmf"`, the normalized similarity matrix
`T = I - L` is approximated by a rank-`k` non-negative factorization
`T ~= U U'`. Each vertex is assigned to the cluster corresponding to the
largest entry in its row of `U`.

The similarity matrix `T` is dense even when the incidence matrix is
sparse. For sparse hypergraphs, it is constructed from the sparse
Laplacian and factorized as a dense matrix, requiring 8 n^2 bytes of
storage (approximately 350 MB for 6,630 vertices). For sparse
hypergraphs with more than 15,000 vertices, this method raises a
`hypergraphs_sparse_too_large` error.

With `type = "random_walk"`, edge-dependent vertex weights, such as
those supplied through the `weight` argument of
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
change the resulting partition. With edge-independent vertex weights,
the hypergraph random walk reduces to a graph random walk. The
random-walk Laplacian is particularly suitable for tf-idf-weighted text
hypergraphs.

Both algorithms are stochastic and use `nstart` initializations. Supply
a `seed` for reproducible results. For consequential results, assess and
report the stability of the partition across multiple random seeds.

The spectral embedding is uniquely defined as a subspace only if the
`k`-th and `(k + 1)`-th smallest Laplacian eigenvalues differ. If these
eigenvalues coincide within `sqrt(.Machine$double.eps)`, the choice of
eigenvectors is not unique and the resulting partition depends on the
eigensolver. In this case, `algorithm = "spectral"` issues a
`hypergraphs_tied_spectrum` warning. No such warning is issued when
`what = "eigenvalues"`, because no partition is computed. Use the
eigenvalues to identify a suitable value of `k` followed by a spectral
gap.

The `what` argument controls whether the function returns the cluster
assignments, the spectral embedding, the Laplacian eigenvalues or, for
symmetric NMF, the graded cluster memberships. All results are returned
as tidy data frames.

## Examples

``` r
hg <- text_hypergraph(c(
  cooking_1 = "simmer the soup with onions and carrots",
  cooking_2 = "this soup recipe needs salt on a cold night",
  space_1 = "the telescope revealed a distant galaxy and stars",
  space_2 = "astronomers aimed the telescope at the stars all night"
), stop_words = c("the", "with", "and", "a", "this", "at", "on", "all"))
hg_cluster(hg, k = 2, type = "random_walk", seed = 1)
#>        node   cluster
#> 1 cooking_1 Cluster 1
#> 2 cooking_2 Cluster 1
#> 3   space_1 Cluster 2
#> 4   space_2 Cluster 2
hg_cluster(hg, k = 2, seed = 1, what = "embedding")
#>        node   cluster   pi      dim1       dim2
#> 1 cooking_1 Cluster 1 0.20 0.5695852 -0.8219323
#> 2 cooking_2 Cluster 1 0.30 0.8513708 -0.5245643
#> 3   space_1 Cluster 2 0.25 0.6550598  0.7555770
#> 4   space_2 Cluster 2 0.25 0.8037070  0.5950253
hg_cluster(hg, k = 2, seed = 1, what = "eigenvalues", n = 5)
#>   index         value        gap
#> 1     1 -5.848599e-17 0.07162811
#> 2     2  7.162811e-02 0.17318608
#> 3     3  2.448142e-01 0.23041019
#> 4     4  4.752244e-01         NA
```
