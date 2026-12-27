# Correlation of hyperdegrees across interaction orders

Calculate the Pearson correlation between node hyperdegrees at different
hyperedge sizes. For each pair of distinct hyperedge sizes \\s \< t\\
present in the hypergraph, correlate the number of hyperedges of size
\\s\\ containing each node with the number of hyperedges of size \\t\\
containing that node.

## Usage

``` r
hg_degree_correlation(hg)
```

## Arguments

- hg:

  A `net_hg` object with a dense or sparse incidence matrix.

## Value

A `data.frame` with one row per pair of distinct hyperedge sizes present
in the hypergraph, where `size_1 < size_2`, and the following columns:

- `size_1`: The smaller hyperedge size.

- `size_2`: The larger hyperedge size.

- `correlation`: The Pearson correlation coefficient, or `NA` if
  undefined.

- `n_nodes`: The number of nodes included in the calculation.

## Details

For example, the sizes 2, 3 and 4 give the correlations \\\rho\_{2,3}\\,
\\\rho\_{2,4}\\ and \\\rho\_{3,4}\\. A high positive correlation
indicates that nodes participating frequently in interactions of one
size also tend to participate frequently in interactions of another
size.

All nodes are included in every correlation. Nodes that do not belong to
any hyperedges of a given size are assigned a hyperdegree of zero for
that size. Hyperedge sizes smaller than two are excluded.

A correlation is undefined and returned as `NA` if either of the two
size-specific hyperdegree vectors is constant.

Unlike `degree_correlation()` in hypergraphx 1.8.0, which returns a
square matrix of dimension `max_size - 1` and includes absent hyperedge
sizes with `NaN` entries, this function returns only pairs of hyperedge
sizes present in the hypergraph. The correlations have been verified
against hypergraphx with a tolerance of `1e-12`.

## Conditions

Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object or
contains fewer than two distinct hyperedge sizes of at least two.

## See also

[`hg_assortativity()`](https://pak.dynasite.org/hypergraphs/reference/hg_assortativity.md).

## Examples

``` r
groups <- data.frame(
  member = c("a", "b", "a", "c", "b", "c", "a", "d",
             "a", "b", "c", "a", "b", "d", "c", "d", "e"),
  group  = c("p1", "p1", "p2", "p2", "p3", "p3", "p4", "p4",
             "t1", "t1", "t1", "t2", "t2", "t2", "t3", "t3", "t3")
)
hg <- hypergraph_membership(groups, node = "member", hyperedge = "group")
hg_degree_correlation(hg)
#>   size_1 size_2 correlation n_nodes
#> 1      2      3   0.7844645       5
```
