# Evaluate partition quality on a hypergraph projection

Computes graph partition quality measures on a hypergraph projection,
using the association projection by default. The measures include
unweighted coverage, weighted coverage, performance, weighted modularity
and conductance.

## Usage

``` r
hg_community_quality(
  hg,
  partition,
  method = c("association", "citation"),
  duplicate_edges = c("count", "collapse"),
  self_association = FALSE,
  edge_source = NULL
)
```

## Arguments

- hg:

  A static `net_hg` object.

- partition:

  Community assignments supplied as an
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  result, a tidy table of nodes and community labels, or a named vector
  of community labels. Each node in the projection must have a single
  non-missing community label. If a node is assigned conflicting labels,
  an error of class `hypergraphs_bad_input` is raised.

- method:

  Character string specifying the projection on which to evaluate the
  partition: `"association"` (default) for the association graph or
  `"citation"` for the undirected citation graph.

- duplicate_edges:

  How to handle hyperedges with identical member sets. Use `"count"`
  (default) to count every occurrence or `"collapse"` to count each
  distinct member set once.

- self_association:

  Logical. For `method = "association"`, whether to include a
  source-to-member term. Defaults to `FALSE`.

- edge_source:

  Source node of each hyperedge. Required for the citation projection or
  when `self_association = TRUE`. If `NULL`, uses the `source`
  attribute. Supply a column name, a vector in hyperedge order, a vector
  named by hyperedge, or a data frame with `edge` and `source` columns.

## Value

A one-row data frame with columns `coverage`, `weighted_coverage`,
`performance`, `modularity`, `conductance` and `n_communities`.

## Details

Conductance is reported as the maximum (worst) conductance across all
communities. For a community \\S\\, conductance is defined as \\cut(S,
\bar S) / min(vol(S), vol(\bar S))\\, where \\\bar S\\ is the complement
of the community. Lower conductance indicates a better partition.

## Examples

``` r
meetings <- data.frame(
  member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "c", "x"),
  meeting = c("m1", "m1", "m1", "m2", "m2", "m2", "m3", "m3", "m3",
              "m4", "m4")
)
hg <- hypergraph_membership(meetings, node = "member", hyperedge = "meeting")
groups <- c(a = "A", b = "A", c = "A", x = "B", y = "B", z = "B")
hg_community_quality(hg, groups)
#>    coverage weighted_coverage performance modularity conductance n_communities
#> 1 0.8571429         0.8181818   0.9333333  0.2809917        0.25             2
```
