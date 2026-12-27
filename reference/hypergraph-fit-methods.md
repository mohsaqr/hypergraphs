# Methods for stored hypergraph fits

These methods read fitted objects of classes `net_hg_measures`,
`net_hg_cluster` and `net_hg_transduction`. For new analyses, use
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`hg_cluster()`](https://pak.dynasite.org/hypergraphs/reference/hg_cluster.md)
and
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
to obtain tables.

## Usage

``` r
# S3 method for class 'net_hg_cluster'
print(x, ...)

# S3 method for class 'net_hg_cluster'
summary(object, ...)

# S3 method for class 'net_hg_cluster'
hg_get(x, what = "assignments", ..., top = NULL)

# S3 method for class 'net_hg_cluster'
plot(x, what = c("both", "spectrum", "embedding"), n_values = NULL, ...)

# S3 method for class 'net_hg_transduction'
print(x, ...)

# S3 method for class 'net_hg_transduction'
summary(object, ...)

# S3 method for class 'net_hg_transduction'
hg_get(x, what = c("predictions", "scores"), ..., top = NULL)

# S3 method for class 'net_hg_transduction'
plot(x, ...)

# S3 method for class 'net_hg_measures'
print(x, ...)

# S3 method for class 'net_hg_measures'
hg_get(
  x,
  what = c("nodes", "edges", "global"),
  ...,
  sort_by = NULL,
  top = NULL
)
```

## Arguments

- x, object:

  A stored measures, clustering or label propagation fit.

- ...:

  Leave empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
  Other methods ignore extras.

- what:

  For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  on measures, choose `"nodes"` (default), `"edges"` or `"global"`, the
  one row of
  [`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md)
  with `what = "summary"`. A clustering fit has one table,
  `"assignments"`, with cluster labels, stationary probabilities and
  embedding coordinates. For label propagation, choose `"predictions"`
  (default) or `"scores"` for one row per node and class. For a
  clustering plot, choose `"spectrum"`, `"embedding"` or `"both"`
  (default). With no spectrum, the default shows just the embedding.

- top:

  Number of table rows to keep after ordering (default all).

- n_values:

  Number of smallest eigenvalues to plot. `NULL` uses the smaller of
  three times the cluster count and the node count.

- sort_by:

  For measures, rank nodes by `"hyperdegree"`, `"node_strength"` or
  `"max_edge_size"` and edges by `"size"`, largest first. `NULL` keeps
  the original order.

## Value

[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns the selected data frame.
[`print()`](https://rdrr.io/r/base/print.html) returns the fit
invisibly. [`summary()`](https://rdrr.io/r/base/summary.html) returns
cluster sizes or prediction counts by class invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows a cluster
diagnostic or a heatmap of class scores and returns a ggplot for a
single panel.
