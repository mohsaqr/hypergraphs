# Compare community structure across network representations

Compares community detection results obtained from different
representations of the same data, such as the eight GFCC
representations. The comparison uses the AMI medoid of each
[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
fit and includes community size distributions, pairwise adjusted mutual
information (AMI), adjusted Rand index (ARI) and normalized mutual
information (NMI), as well as summaries of the number of communities,
singleton communities and the relative sizes of the two largest
communities.

## Usage

``` r
hg_compare_communities(..., hg = NULL)

# S3 method for class 'hypergraphs_community_comparison'
print(x, n = 10L, ...)

# S3 method for class 'hypergraphs_community_comparison'
hg_get(x, what = c("summary", "similarity", "sizes", "quality"), ...)

# S3 method for class 'hypergraphs_community_comparison'
plot(x, what = c("sizes", "similarity"), ...)
```

## Arguments

- ...:

  At least two uniquely named
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  fits on the same nodes, or a single named list of such fits. The names
  are used as model labels in the output tables. For example,
  `mh = multi, bh = binary` labels the two fits `mh` and `bh`. Must be
  empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
  The [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  ignore additional arguments.

- hg:

  Optional static `net_hg` object on which the fits were computed. If
  supplied,
  [`hg_community_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_community_quality.md)
  is used to evaluate each medoid partition on the projection stored in
  its corresponding fit. For `type = "irmm"`, this is the final
  reweighted clique reduction. The resulting scores are available
  through `hg_get(what = "quality")`. Community quality measures are
  defined only for undirected graphs. A fit obtained from a directed
  citation graph therefore has `NA` quality scores and raises a
  `hypergraphs_undefined_statistic` warning.

- x:

  A `hypergraphs_community_comparison` object.

- n:

  Number of rows of the default table to print. Default `10`.

- what:

  For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  choose `"summary"` (default), `"similarity"`, `"sizes"` or `"quality"`
  (requires `hg`). For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), choose
  `"sizes"` (default) or `"similarity"`.

## Value

A `hypergraphs_community_comparison` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
with the `what` argument to retrieve one of the following tables:

- `"summary"` (default): one row per fit, with columns `model`,
  `medoid_seed`, `n_runs`, `n_communities`, `n_singletons`,
  `n_nontrivial`, `largest_size`, `second_size` and `balance`. Balance
  is the size of the second-largest community divided by the size of the
  largest community.

- `"similarity"`: one row per pair of fits, with columns `model_a`,
  `model_b`, `n_nodes`, `ami`, `ari` and `nmi`. Similarity scores are
  computed on the nodes shared by both medoid partitions. The number of
  shared nodes is reported in `n_nodes`. If fewer than two nodes are
  shared, all three similarity scores are `NA` and a
  `hypergraphs_undefined_statistic` warning is raised.

- `"sizes"`: one row per community in each medoid partition, with
  columns `model`, `rank` and `n_nodes`.

- `"quality"`: one row per fit, with the columns returned by
  [`hg_community_quality()`](https://pak.dynasite.org/hypergraphs/reference/hg_community_quality.md).
  Available only when `hg` is supplied.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
supports the following visualizations:

- `what = "sizes"`: complementary cumulative community size
  distributions, showing the number of communities at least as large as
  a given size. Both axes are logarithmic. Each distinct community size
  is represented by a point, so fits whose communities are all of equal
  size remain visible.

- `what = "similarity"`: a pairwise similarity matrix with AMI below the
  diagonal and ARI above it. Values are displayed in the cells. The
  diverging colour scale ranges from -1 to 1, with white at zero,
  because chance-corrected agreement scores can be negative. Undefined
  values are shown in grey.

For `plot`, a ggplot object.

## Examples

``` r
dat <- data.frame(
  member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z"),
  edge = rep(paste0("e", 1:4), each = 3)
)
h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
if (requireNamespace("igraph", quietly = TRUE)) {
  multi <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2)
  binary <- hg_communities(h, n_runs = 2, trials = 2, seeds = 1:2,
                           duplicate_edges = "collapse")
  comparison <- hg_compare_communities(mh = multi, bh = binary)
  hg_get(comparison)
  hg_get(comparison, what = "similarity")
}
#>   model_a model_b n_nodes ami ari nmi
#> 1      mh      bh       6   1   1   1
```
