# Structural measures for a hypergraph

Node, hyperedge and whole-hypergraph measures of a
[net_hg](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
read from its incidence matrix. `what` selects the table.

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

  A
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  (or any hypergraphs `net_hg`).

- what:

  Which table: `"nodes"` (default; one row per node with `hyperdegree`,
  `strength`, `max_edge_size` and `n_neighbors`, the distinct nodes it
  shares a hyperedge with), `"edges"` (one row per hyperedge with its
  `size`), `"overlap"` (one row per pair of hyperedges, `edge_1` and
  `edge_2`, with `overlap`, `overlap_coefficient` and `jaccard`),
  `"summary"` (one row per scalar `measure` with its `value`: `n_nodes`,
  `n_hyperedges`, `density`, `avg_edge_size` and
  `pairwise_participation`), `"distribution"` (the empirical
  distribution of `measure`, as a `hypergraphs_distribution` table whose
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
  complementary cumulative distribution), or `"components"` (one row per
  connected component through shared hyperedges, with its `n_nodes`,
  `n_edges`, `share` of nodes and `diameter`).

- measure:

  For `what = "distribution"`: `"hyperdegree"` (default), `"strength"`,
  `"n_neighbors"` (node measures) or `"size"` (hyperedge cardinality).

## Value

A base `data.frame`, one row per node, edge, edge pair, measure,
distinct value, or component according to `what`.

## Details

Let \\B = (b\_{ij})\\ be the binary incidence matrix, with \\b\_{ij} =
1\\ when node \\i\\ is in hyperedge \\j\\. The hyperdegree of a node is
its row sum, and the size of a hyperedge is its column sum. The overlap
of hyperedges \\i\\ and \\j\\ is the \\(i, j)\\ entry of \\B^\top B\\;
the overlap coefficient divides it by the smaller of the two sizes, and
the Jaccard index by the size of their union.

A hypergraph with no hyperedges gives zero measures and tables with no
rows.

## References

Lee, G., Bu, F., Eliassi-Rad, T., & Shin, K. (2025). A survey on
hypergraph mining: patterns, tools, and generators. *ACM Computing
Surveys*, 57(8), 203.
[doi:10.1145/3719002](https://doi.org/10.1145/3719002)

Do, M. T., Yoon, S., Hooi, B., & Shin, K. (2020). Structural patterns
and generative models of real-world hypergraphs. arXiv:2006.07060.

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
#>                  measure     value
#> 1                n_nodes 3.0000000
#> 2           n_hyperedges 6.0000000
#> 3                density 0.5555556
#> 4          avg_edge_size 1.6666667
#> 5 pairwise_participation 1.0000000
hg_measures(hg, what = "components")
#>   component n_nodes n_edges share diameter
#> 1         1       3       6     1        1
```
