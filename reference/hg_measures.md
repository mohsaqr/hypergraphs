# Structural measures of a hypergraph

Computes structural measures of individual nodes, hyperedges and the
entire hypergraph from the incidence matrix of a
[net_hg](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
object. The `what` argument selects the type of measures to return.

## Usage

``` r
hg_measures(
  hg,
  what = c("nodes", "edges", "overlap", "summary", "distribution", "components"),
  measure = c("hyperdegree", "strength", "n_neighbors", "size")
)
```

## Arguments

- hg:

  A hypergraph of class `net_hg`, such as one created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).

- what:

  Character string specifying the table to return:

  `"nodes"`

  :   Node measures (default). One row per node, with columns
      `hyperdegree`, `strength`, `max_edge_size` and `n_neighbors`. The
      latter is the number of distinct other nodes that share at least
      one hyperedge with the node.

  `"edges"`

  :   Hyperedge sizes. One row per hyperedge, with column `size`.

  `"overlap"`

  :   Pairwise hyperedge overlap. One row per pair of hyperedges,
      identified by `edge_1` and `edge_2`, with columns `overlap`,
      `overlap_coefficient` and `jaccard`.

  `"summary"`

  :   Measures of the whole hypergraph, in one row. `n_nodes` and
      `n_hyperedges` are the numbers of nodes and hyperedges. `density`
      is the number of hyperedges divided by the number of possible
      hyperedges of that size when all hyperedges have one size, and
      otherwise the mean share of the nodes that a hyperedge holds.
      `avg_edge_size` is the mean hyperedge size (`NA` without
      hyperedges). `pairwise_participation` is the share of the pairs of
      nodes that occur together in at least one hyperedge (`NA` for a
      sparse hypergraph of more than 5,000 nodes).

  `"distribution"`

  :   Empirical distribution of the measure specified by `measure`.
      Returns a table of class `hypergraphs_distribution`, with one row
      per distinct value. Its
      [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
      displays the complementary cumulative distribution.

  `"components"`

  :   Connected components defined by shared hyperedges. One row per
      component, with columns `n_nodes`, `n_edges`, `share` (proportion
      of all nodes in the component) and `diameter`.

- measure:

  Character string specifying the measure to use when
  `what = "distribution"`: `"hyperdegree"` (default), `"strength"` or
  `"n_neighbors"` for node measures, or `"size"` for hyperedge
  cardinality.

## Value

A base `data.frame` with one row per node, hyperedge, hyperedge pair,
distinct measure value or connected component, depending on `what`, or
one row for the whole hypergraph with `what = "summary"`.

## Details

Let \\B = (b\_{ij})\\ be the binary incidence matrix, where \\b\_{ij} =
1\\ if node \\i\\ belongs to hyperedge \\j\\, and zero otherwise. The
hyperdegree of a node is the corresponding row sum of \\B\\, and the
size of a hyperedge is the corresponding column sum.

The overlap between hyperedges \\i\\ and \\j\\ is the number of nodes
they share, given by entry \\(i, j)\\ of the matrix \\B^\top B\\. The
overlap coefficient is the overlap divided by the size of the smaller
hyperedge. The Jaccard index is the overlap divided by the size of the
union of the two hyperedges.

For a hypergraph with no hyperedges, measures are zero and the
corresponding empty tables contain no rows.

## See also

[`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
[`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

## Examples

``` r
hg <- text_hypergraph(c(
  a = "salt and soup and onions",
  b = "soup and salt",
  c = "stars and sky"
))
hg_measures(hg)
#>   node hyperdegree strength max_edge_size n_neighbors
#> 1    a           4        8             3           2
#> 2    b           3        7             3           2
#> 3    c           3        5             3           2
hg_measures(hg, what = "summary")
#>   n_nodes n_hyperedges   density avg_edge_size pairwise_participation
#> 1       3            6 0.5555556      1.666667                      1
hg_measures(hg, what = "components")
#>   component n_nodes n_edges share diameter
#> 1         1       3       6     1        1
```
