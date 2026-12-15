# Quality of a projected-hypergraph partition

Reports graph-partition diagnostics on the association projection:
unweighted coverage, weighted coverage, performance, weighted
modularity, and conductance. Conductance is the maximum (worst)
community conductance \\cut(S, \bar S) / min(vol(S), vol(\bar S))\\;
lower is better.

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

  A static `net_hg`.

- partition:

  An
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  result, a tidy node/label table, or a named label vector. Every
  projected node needs one non-missing label; a node repeated with
  different labels raises `hypergraphs_bad_input`.

- method:

  The projection the partition is scored on: the `"association"` graph
  (default) or the undirected `"citation"` graph.

- duplicate_edges:

  Count repeated member sets each time (`"count"`, the default) or once
  (`"collapse"`).

- self_association:

  For `"association"`, set `TRUE` to include a source-to-member term.
  The default is `FALSE`.

- edge_source:

  Source node for each hyperedge, required for citation or
  self-association. `NULL` uses the `source` attribute. Supply a column
  name, a vector in edge order or named by edge, or a data frame with
  `edge` and `source` columns.

## Value

A one-row data frame with `coverage`, `weighted_coverage`,
`performance`, `modularity`, `conductance` and `n_communities`.

## References

Fortunato, S. (2010). Community detection in graphs. *Physics Reports*,
486(3-5), 75-174.
[doi:10.1016/j.physrep.2009.11.002](https://doi.org/10.1016/j.physrep.2009.11.002)

Newman, M. E. J., & Girvan, M. (2004). Finding and evaluating community
structure in networks. *Physical Review E*, 69, 026113.
[doi:10.1103/PhysRevE.69.026113](https://doi.org/10.1103/PhysRevE.69.026113)

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382, 20230141.
[doi:10.1098/rsta.2023.0141](https://doi.org/10.1098/rsta.2023.0141)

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
