# Hypergraph centralities

The hypergraph method of
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
computes one or more centrality measures for a
[net_hg](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
object. Clique-motif eigenvector centrality (CEC) measures node
importance through the pairwise clique expansion of the hypergraph,
whereas Z-eigenvector centrality (ZEC) and H-eigenvector centrality
(HEC) account for higher-order interactions directly.

## Usage

``` r
# S3 method for class 'net_hg'
hg_centrality(
  x,
  type = "clique",
  sort_by = NULL,
  n = Inf,
  max_iter = 1000L,
  tol = 1e-08,
  normalize = TRUE,
  damping = 0.85,
  edge_weights = NULL,
  alpha = NULL,
  ...
)
```

## Arguments

- x:

  A hypergraph of class `net_hg`, such as one created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).

- type:

  Character vector specifying the centrality measures to compute.
  Possible values are `"clique"` (default), `"Z"`, `"H"`, `"pagerank"`,
  `"subhypergraph"`, and `"katz"`. The `"Z"` and `"H"` measures require
  a uniform hypergraph.

- sort_by:

  Optional name of a centrality measure by which to sort the results in
  decreasing order, with ties broken by node name. By default, the
  original node order is preserved.

- n:

  Maximum number of rows to return after sorting. By default, all rows
  are returned. For example, `sort_by = "clique", n = 10` returns the
  ten nodes with the highest clique-motif centrality.

- max_iter:

  Maximum number of power iterations for the `"Z"` and `"H"`
  centralities. Defaults to `1000`. The `"clique"` centrality is
  computed directly from the Perron vector of each connected component
  and does not require iteration.

- tol:

  Convergence tolerance for the `"Z"` and `"H"` iterations, measured as
  the L1 distance between successive iterates. Defaults to `1e-8`. If
  convergence is not reached within `max_iter` iterations, a warning of
  class `hypergraphs_no_converge` is issued.

- normalize:

  Logical. If `TRUE` (default), each eigenvector centrality vector is
  scaled to have unit L2 norm. If `FALSE`, `"clique"` centrality is
  scaled to have a maximum of 1, as in
  [`igraph::eigen_centrality()`](https://r.igraph.org/reference/eigen_centrality.html).
  This argument does not affect `"pagerank"`, which always sums to 1,
  `"subhypergraph"`, which is returned on its natural logarithmic scale,
  or `"katz"`, which is returned on its original scale.

- damping:

  Numeric scalar strictly between 0 and 1 specifying the PageRank
  damping factor, i.e. the probability of following the random walk
  rather than teleporting. Defaults to `0.85`. Used only for
  `type = "pagerank"`.

- edge_weights:

  `NULL`, a positive numeric scalar recycled across all hyperedges, or a
  positive numeric vector with one element per hyperedge. Specifies the
  hyperedge weights of the random walk used to compute PageRank. A value
  of `1` assigns equal weight to all hyperedges. If `NULL`, the weights
  are the window counts for hypergraphs created by
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  or are determined by a dispersion-based heuristic otherwise. The
  heuristic assigns unit weights when the incidence matrix is binary.
  Used only for `type = "pagerank"`.

- alpha:

  Numeric scalar specifying the attenuation factor for `type = "katz"`.
  Must lie in \\(0, 1/\lambda\_{max})\\, where \\\lambda\_{max}\\ is the
  largest eigenvalue of the hypergraph adjacency matrix. There is no
  default. Omitting `alpha` when requesting Katz centrality, or
  specifying a value at or above the upper bound, raises
  `hypergraphs_bad_input`. In the latter case, the error message reports
  the upper bound.

- ...:

  Must be empty. Supplying an argument supported only by the
  memory-network method raises `hypergraphs_bad_input`.

## Value

A base `data.frame` with one row per node, or up to `n` rows if
requested, and one column for each requested centrality measure.

## Details

Other available measures include hypergraph PageRank, subhypergraph
centrality, and Katz centrality.

**Clique-motif eigenvector centrality (CEC)** (`"clique"`) is the
leading eigenvector of the weighted clique adjacency matrix \\W\\, whose
entries are \\W\_{ij} = \|\\e : i, j \in e\\\|\\, the number of
hyperedges containing both nodes. Incidence magnitudes are ignored. With
`normalize = FALSE`, the result agrees with
[`igraph::eigen_centrality()`](https://r.igraph.org/reference/eigen_centrality.html)
applied to the graph returned by
`pairwise_network(hg, weighted = FALSE)`.

**Z-eigenvector centrality (ZEC)** (`"Z"`) is computed by shifted power
iteration on the hyperedge tensor, solving \$\$\lambda x_i = \sum\_{e
\ni i} \prod\_{j \in e,\\ j \neq i} x_j.\$\$

**H-eigenvector centrality (HEC)** (`"H"`) solves the equation
\$\$\lambda x_i^{k-1} = \sum\_{e \ni i} \prod\_{j \in e,\\ j \neq i}
x_j,\$\$ where \\k\\ is the common hyperedge size.

ZEC and HEC are defined only for uniform hypergraphs, in which all
hyperedges have the same size. Requesting either measure for a
nonuniform hypergraph raises `hypergraphs_nonuniform_hypergraph`.
Clique-motif centrality or PageRank can be used instead.

The Z-eigenvector need not be unique for a disconnected hypergraph.
Different iterations may converge to different solutions of the
eigen-equation. ZEC values should therefore be compared only within a
connected hypergraph.

**Hypergraph PageRank** (`"pagerank"`) is the stationary distribution of
a damped random walk with edge-dependent vertex weights (EDVW). From a
node \\v\\, the walk selects an incident hyperedge \\e \ni v\\ with
probability proportional to its weight \\w(e)\\, then selects a node \\u
\in e\\ with probability proportional to its edge-dependent vertex
weight \\\gamma_e(u)\\. These vertex weights are the entries of the
incidence matrix, corresponding to occurrence counts for hypergraphs
created by
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md).
With probability \\1 - \mathrm{damping}\\, the walk instead teleports to
a uniformly selected node.

With edge-independent vertex weights, as in a binary incidence matrix,
the walk is equivalent to PageRank on the weighted clique expansion with
edge weights \\\sum\_{e \ni u,v} w(e)/\delta(e)\\. Edge-dependent vertex
weights are necessary, but not sufficient, for the hypergraph walk to
capture information beyond this pairwise representation.

Nodes that belong to no hyperedge, such as those remaining after
filtering by `min_weight` or `min_size`, teleport at every step and
receive only teleportation mass. The stationary distribution of the
corresponding undamped walk is returned in the `pi` column of the result
of
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md).

**Subhypergraph centrality** (`"subhypergraph"`) is the natural
logarithm of the diagonal entries of the matrix exponential of the
clique adjacency matrix \\W\\, \\\log\[\exp(W)\]\_{ii}\\. The adjacency
matrix is constructed from binary incidence, so its entries count shared
hyperedges. The measure accounts for closed walks starting and ending at
each node, weighting walks by the reciprocal of the factorial of their
length. This definition agrees with the HypergraphX 1.5 implementation
used in the analysis of legal hypergraphs.

**Katz centrality** (`"katz"`) measures the weighted number of walks
originating at each node. It uses the hypergraph adjacency matrix \\A\\,
where \\A\_{ij}\\ is the number of hyperedges containing both nodes
\\i\\ and \\j\\. Walks of length \\k\\ are discounted by \\\alpha^k\\:
\$\$x = \sum\_{k \ge 1} \alpha^k A^k \mathbf{1} = (I - \alpha A)^{-1}
\alpha A \mathbf{1}, \qquad 0 \< \alpha \< 1/\lambda\_{max}(A).\$\$

Katz centrality is returned without normalization. Alpha centrality with
unit exogenous status also includes walks of length zero and is
therefore equal to `katz + 1`. This equivalence has been tested against
[`igraph::alpha_centrality()`](https://r.igraph.org/reference/alpha_centrality.html)
applied to the clique expansion. With the fixed attenuation factor
\\\alpha = 2^{-n}\\, rescaling the vector to sum to 1 gives the result
of XGI's `katz_centrality()`, as verified by testing. Katz centrality is
the only supported measure for hypergraphs with sparse incidence
matrices.

## Conditions

Invalid arguments raise `hypergraphs_bad_input`. Requesting a centrality
measure other than `"katz"` for a hypergraph stored as a sparse matrix
raises `hypergraphs_sparse_unsupported`. If an eigenvector iteration
fails to converge within `max_iter` iterations, a warning of class
`hypergraphs_no_converge` is issued and the last iterate is returned.

## See also

[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md),
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md).

## Examples

``` r
hg <- text_hypergraph(c(
  a = "salt and soup and onions",
  b = "soup and salt",
  c = "stars and salt"
))
hg_centrality(hg, type = "clique")
#>   node    clique
#> 1    a 0.6059128
#> 2    b 0.6059128
#> 3    c 0.5154991
hg_centrality(hg, type = c("clique", "katz"), alpha = 0.1)
#>   node    clique      katz
#> 1    a 0.6059128 0.9354839
#> 2    b 0.6059128 0.9354839
#> 3    c 0.5154991 0.7741935
```
