# Compare graph and hypergraph representations

Compares four representations of the same data:

## Usage

``` r
hg_representations(hg, graph = c("clique", "citation"), edge_source = NULL)
```

## Arguments

- hg:

  A static hypergraph of class `net_hg`, typically a snapshot of a
  temporal hypergraph created by
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- graph:

  Graph projection to use for the comparison. Either `"clique"`
  (default) or `"citation"`. The latter requires hyperedge sources. See
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

- edge_source:

  For `graph = "citation"`, the source nodes of the hyperedges. Specify
  a hyperedge attribute name, a vector of source nodes in hyperedge
  order or named by hyperedge, or a data frame with `edge` and `source`
  columns. The default, `NULL`, uses the `source` hyperedge attribute.
  See
  [`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

## Value

A base data frame with one row per representation, in the order `bg`,
`mg`, `bh`, `mh`, and the following columns:

- `representation`: representation identifier.

- `type`: either `"graph"` or `"hypergraph"`.

- `n_nodes`: number of nodes.

- `n_edges`: number of edges or hyperedges.

- `mean_degree`: mean node degree.

- `median_degree`: median node degree.

For a directed citation graph, the data frame also includes
`median_out_degree` and `median_in_degree`. The `mean_degree` column
gives the mean out-degree, which equals the mean in-degree.

In a hypergraph, the degree of a node is the number of hyperedges
containing it. Degree statistics include all nodes of the hypergraph,
including those that do not belong to any hyperedge.

## Details

- `bg`: a binary graph with distinct edges.

- `mg`: a multigraph retaining edge multiplicities.

- `bh`: a binary hypergraph with distinct hyperedge member sets.

- `mh`: a multihypergraph retaining repeated hyperedge member sets as
  separate hyperedges.

The graph representations are obtained by projecting the hypergraph onto
a graph. For collaboration data, the clique expansion connects every
pair of nodes belonging to the same hyperedge, such as members of a
tribunal. For citation data with hyperedge sources, the citation graph
connects each citing decision to every cited decision in its citation
block.

The resulting degree statistics allow comparisons of node connectivity
across the four representations.

In the citation multigraph (`mg`), each cited decision is counted once
per citation block because repeated citations within a block correspond
to a single hyperedge membership. For
[gfcc_citations](https://pak.dynasite.org/hypergraphs/reference/gfcc_citations.md),
this results in 77,279 edges from 77,284 citation rows. Use the original
citation rows when individual citation occurrences need to be counted.

## Examples

``` r
tribunals <- data.frame(
  member = c("p1", "a1", "a2", "p2", "a1", "a3", "p1", "a1", "a2"),
  case = rep(c("A", "B", "C"), each = 3)
)
hg <- hypergraph_membership(tribunals, node = "member", hyperedge = "case")
hg_representations(hg)
#>   representation       type n_nodes n_edges mean_degree median_degree
#> 1             bg      graph       5       6         2.4             2
#> 2             mg      graph       5       9         3.6             4
#> 3             bh hypergraph       5       2         1.2             1
#> 4             mh hypergraph       5       3         1.8             2
```
