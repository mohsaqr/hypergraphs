# Pairwise network projection of a hypergraph

Projects a hypergraph onto a network of its nodes. Two nodes are joined
when they belong to a common hyperedge, and the weight of the edge is
determined by `type`.

## Usage

``` r
pairwise_network(
  hg,
  type = c("clique", "association", "citation"),
  weighted = NULL,
  duplicate_edges = c("count", "collapse"),
  self_association = FALSE,
  edge_source = NULL,
  directed = FALSE
)
```

## Arguments

- hg:

  A hypergraph of class `net_hg`, such as one created by
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  or
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).

- type:

  Projection method: `"clique"` (default), `"association"`, or
  `"citation"`.

- weighted:

  Logical. For `type = "clique"` only, use the incidence weights
  (`TRUE`, the default) or the binary membership pattern (`FALSE`).
  Specifying this argument for another projection method is an error, as
  the other methods are based on membership.

- duplicate_edges:

  For `type = "association"` or `"citation"`, how to handle repeated
  hyperedges. With `"count"` (default), each occurrence contributes
  separately (a multi-hypergraph). With `"collapse"`, each distinct
  member set contributes once (a binary hypergraph).

- self_association:

  Logical. For `type = "association"`, include an additional
  source-to-member association term. This requires a source node for
  each hyperedge, supplied through `edge_source` or the `source` column
  of the hyperedge attributes (`hg_get(hg, what = "edge_data")`). For a
  source node `u`, each occurrence of a target node `v` in a hyperedge
  sourced by `u` contributes `1 / sum_e |e|`, where the sum of hyperedge
  sizes is taken over all hyperedges sourced by `u`.

- edge_source:

  Source node of each hyperedge. Specify the name of a hyperedge
  attribute column, a vector of length `n_hyperedges`, a named vector
  indexed by hyperedge, or a data frame with columns `edge` and
  `source`. Assigning different sources to the same hyperedge in a data
  frame raises a `hypergraphs_bad_input` error. If `NULL`, the hyperedge
  attribute column named `source` is used. Applies when
  `self_association = TRUE` or `type = "citation"`.

- directed:

  Logical. For `type = "citation"`, retain the direction from source to
  member. Defaults to `FALSE`.

## Value

An object of class `net_hg_pairwise`, which also inherits from
`netobject` and `cograph_network`. It contains the weighted adjacency
matrix (`weights`), nodes, and edges of the projection. The matrix has a
zero diagonal and is symmetric unless `directed = TRUE`. `hg_get(x)`
returns a data frame with one row per pair with non-zero weight and
columns `from`, `to`, and `weight`, sorted by `from` and then by `to`.

## Details

With `type = "clique"`, each hyperedge of size \\\|e\|\\ joins all
\\\|e\|(\|e\|-1)/2\\ unordered pairs of its members. The contribution of
a hyperedge to a pair is the product of the two members' incidence
weights. In an unweighted hypergraph, or with `weighted = FALSE`, every
contribution is one, and the weight of an edge is the number of
hyperedges containing both nodes.

With `type = "association"`, the contribution of each hyperedge is
divided by its size minus one. The weight of an edge between nodes \\u\\
and \\v\\ is

\$\$w(\\u,v\\) = \sum\_{e \supseteq \\u,v\\} \frac{1}{\|e\| - 1}\$\$

Each hyperedge of size at least two contributes a total weight of one to
the edges incident on each of its members. Consequently, the weighted
degree of a node equals the number of such hyperedges containing it.
Hyperedges of size one contain no pairs and make no contribution.

With `type = "citation"`, each hyperedge defines an edge from its source
node to each of its members. This converts a hypergraph of citation
blocks into an ordinary citation network. Repeated edges are either
counted to obtain edge weights (`duplicate_edges = "count"`) or
collapsed to obtain a binary network (`duplicate_edges = "collapse"`).
The network is undirected by default; set `directed = TRUE` to retain
the direction from source to member. In the undirected network, two
nodes that cite each other are joined by the sum of both counts with
`"count"` and by a weight of one with `"collapse"`.

The resulting network can be plotted with cograph. It can also be passed
to
[`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
to construct hyperedges from its cliques. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract its edges.

## Conditions

A `hypergraphs_bad_input` error is raised if an argument does not apply
to the selected projection method or if a source node is missing for any
hyperedge when `self_association = TRUE` or `type = "citation"`.

## See also

[`hg_line_graph()`](https://pak.dynasite.org/hypergraphs/reference/hg_line_graph.md)
for a projection onto hyperedges.

## Examples

``` r
meetings <- data.frame(
  person = c("Alice", "Bob", "Carol", "Alice", "Bob", "Dave", "Eve"),
  meeting = c("m1", "m1", "m1", "m2", "m2", "m3", "m3"))
meeting_hg <- hypergraph(meetings, node = "person", hyperedge = "meeting")
meeting_network <- pairwise_network(meeting_hg)
hg_get(meeting_network)
#>    from    to weight
#> 1 Alice   Bob      2
#> 2 Alice Carol      1
#> 3   Bob Carol      1
#> 4  Dave   Eve      1
association_network <- pairwise_network(meeting_hg, type = "association")
hg_get(association_network)
#>    from    to weight
#> 1 Alice   Bob    1.5
#> 2 Alice Carol    0.5
#> 3   Bob Carol    0.5
#> 4  Dave   Eve    1.0
```
