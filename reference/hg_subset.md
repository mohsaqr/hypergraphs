# Subset a hypergraph

Extracts a sub-hypergraph while preserving incidence weights, hyperedge
metadata, and multiplicities. Hyperedges can be selected by name, member
nodes, attribute values, or size.

## Usage

``` r
hg_subset(
  hg,
  edges = NULL,
  nodes = NULL,
  where = NULL,
  size = NULL,
  component = c("all", "largest"),
  drop_isolated = TRUE
)
```

## Arguments

- hg:

  A `net_hg` object, such as one returned by
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md),
  [`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md),
  or
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).

- edges:

  Hyperedges to retain, specified as a character vector of hyperedge
  names or a data frame containing an `edge` column. This allows results
  from functions such as
  [`hg_edge_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_edge_centrality.md)
  and
  [`hg_edges()`](https://pak.dynasite.org/hypergraphs/reference/hg_edges.md)
  to be supplied directly.

- nodes:

  Character vector of node names. Only hyperedges whose members are all
  in this vector are retained. The resulting node set consists of
  exactly the specified nodes.

- where:

  A named vector or list of hyperedge attribute values to retain. Each
  element corresponds to a column of the hyperedge metadata and
  specifies one or more acceptable values.
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  retains attributes that are constant within each hyperedge.

- size:

  Numeric vector of hyperedge sizes to retain, measured by the number of
  distinct members. For example, `size = 3` retains hyperedges with
  exactly three members, producing the 3-uniform hypergraph required by
  [`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md).

- component:

  Character string specifying which connected components to retain.
  `"all"` (the default) retains every component; `"largest"` retains
  only the largest connected component. Two nodes are connected if they
  are joined by a chain of shared hyperedges. This option is useful for
  spectral clustering and label spreading, which require a connected
  hypergraph, or for text corpora containing documents that share no
  words with the remaining documents. Component selection is applied
  after the other filters.

- drop_isolated:

  Logical. If `TRUE` (the default), remove nodes that belong to no
  retained hyperedge. Ignored when `nodes` is supplied.

## Value

A `net_hg` object whose incidence matrix is the selected submatrix of
the original incidence matrix. The result remains sparse if the original
incidence matrix is sparse. Hyperedge metadata (`edge_data`), the
multiplicities recorded by
[`hg_snapshot()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshot.md),
and window counts from
[`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md)
are subset accordingly.

For a text hypergraph, the weight, document, sentence and vocabulary
tables are subset as well. With the bag and sentence constructions their
token counts (`n_tokens`, `n_types`, `count`, `doc_freq`) are taken
again over the retained memberships, so they describe the subset. The
window and nearest-neighbor constructions do not record the tokens of a
document, and their tables keep the counts of the corpus as it was
tokenized.

When labels for removed nodes are subsequently supplied to
[`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md),
[`hg_keywords()`](https://pak.dynasite.org/hypergraphs/reference/hg_keywords.md),
or other functions that accept labels, those labels are set aside and a
`hypergraphs_dropped_documents` warning is issued. This allows the
original input table to be reused without manually removing entries for
excluded nodes.

## Details

The `edges`, `nodes`, and `where` selectors can be used together. Only
hyperedges satisfying all supplied conditions are retained. The `nodes`
selector produces a node-induced sub-hypergraph by retaining only
hyperedges whose members are all in the specified node set. The `where`
selector filters hyperedges by their metadata. For example, in a
citation-block hypergraph, `where = c(citing = "153-001")` retains the
hyperedges associated with a single citing decision.

## Examples

``` r
dat <- data.frame(
  member = c("a", "b", "c", "b", "c", "d", "d", "e"),
  event = c("e1", "e1", "e1", "e2", "e2", "e2", "e3", "e3"),
  kind = c("x", "x", "x", "x", "x", "x", "y", "y")
)
hg <- hypergraph_membership(dat, node = "member", hyperedge = "event")
hg_subset(hg, edges = c("e1", "e2"))
#> Hypergraph: 4 nodes, 2 hyperedges (sizes 3: 2)
#> Source: group membership (node = member, hyperedge = event)
#>  hyperedge size members
#>         e1    3 a, b, c
#>         e2    3 b, c, d
hg_subset(hg, nodes = c("b", "c", "d", "e"))
#> Hypergraph: 4 nodes, 2 hyperedges (sizes 2: 1, 3: 1)
#> Source: group membership (node = member, hyperedge = event)
#>  hyperedge size members
#>         e2    3 b, c, d
#>         e3    2    d, e
hg_subset(hg, where = c(kind = "y"))
#> Hypergraph: 2 nodes, 1 hyperedge (sizes 2: 1)
#> Source: group membership (node = member, hyperedge = event)
#>  hyperedge size members
#>         e3    2    d, e
hg_subset(hg, edges = c("e1", "e3"), component = "largest")
#> Hypergraph: 3 nodes, 1 hyperedge (sizes 3: 1)
#> Source: group membership (node = member, hyperedge = event)
#>  hyperedge size members
#>         e1    3 a, b, c
```
