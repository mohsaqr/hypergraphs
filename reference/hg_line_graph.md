# The s-line graph of a hypergraph

Constructs a graph whose vertices are the hyperedges of a hypergraph.
Two vertices are adjacent if the corresponding hyperedges share at least
`s` vertices. The weight of each graph edge is the number of shared
vertices.

## Usage

``` r
hg_line_graph(hg, s = 1, what = c("edges", "matrix"))
```

## Arguments

- hg:

  A hypergraph of class `net_hg`, such as one created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  or
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md).

- s:

  A single integer of at least 1 specifying the minimum number of
  vertices that two hyperedges must share to be adjacent. The default,
  `1`, produces the ordinary line graph.

- what:

  Output format. Either `"edges"` (default) for an edge list or
  `"matrix"` for a symmetric overlap matrix suitable for graph analysis.

## Value

If `what = "edges"`, a base data frame with one row per unordered pair
of hyperedges sharing at least `s` vertices. The columns are `from` and
`to` (hyperedge names) and `weight` (the number of shared vertices).
Rows are sorted by `from` and then by `to`. If no pair meets the overlap
threshold, a zero-row data frame with the same columns is returned.

If `what = "matrix"`, a symmetric matrix with one row and column per
hyperedge. Diagonal entries and overlaps below `s` are set to zero. The
matrix is sparse if the incidence matrix of `hg` is sparse.

## Details

With `s = 1`, the result is the ordinary line graph. Larger values of
`s` require greater overlap between hyperedges and can be used to
parametrize walk-based measures on hyperedges.

The ordinary line graph is the pairwise projection of the dual
hypergraph. Thus, `hg_line_graph(hg, s = 1)` returns the same pairs as
`pairwise_network(dual_hypergraph(hg), weighted = FALSE)`.

## See also

[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)
for the projection onto vertices and
[`dual_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/dual_hypergraph.md)
for interchanging vertices and hyperedges.

## Examples

``` r
hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars",
                        c = "stars and salt"))
hg_line_graph(hg)
#>   from    to weight
#> 1  and  salt      2
#> 2  and  soup      2
#> 3  and stars      2
#> 4 salt  soup      1
#> 5 salt stars      1
#> 6 soup stars      1
hg_line_graph(hg, s = 2)
#>   from    to weight
#> 1  and  salt      2
#> 2  and  soup      2
#> 3  and stars      2
```
