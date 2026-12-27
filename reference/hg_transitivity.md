# Local clustering coefficients of a hypergraph

Computes one or more local clustering coefficients for each node of a
[net_hg](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md)
object.

## Usage

``` r
hg_transitivity(
  hg,
  type = "projection",
  what = c("nodes", "summary"),
  sort_by = NULL,
  n = Inf
)
```

## Arguments

- hg:

  A `net_hg` object, such as one created by
  [`hypergraph_cliques()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_cliques.md),
  [`hypergraph_membership()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_membership.md)
  or
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md).
  Both dense and sparse representations are supported.

- type:

  A character vector specifying one or more coefficients: `"projection"`
  (default), `"extra_overlap"`, `"two_node_union"`, `"two_node_min"` or
  `"two_node_max"`.

- what:

  Output format. `"nodes"` (default) returns one row per node.
  `"summary"` returns one row per requested coefficient, containing the
  mean local clustering coefficient over nodes for which it is defined
  and the number of nodes for which it is undefined.

- sort_by:

  For `what = "nodes"`, an optional coefficient type by which to sort
  the rows in decreasing order. Ties are broken by node name, and `NA`
  values are placed last.

- n:

  Maximum number of node rows to return after sorting. A positive whole
  number or `Inf` (default) to return all rows.

## Value

A base `data.frame` with the following columns:

- For `what = "nodes"`, one row per node, with a `node` column and one
  numeric column per requested coefficient type. Coefficients range from
  0 to 1, with `NA` for undefined values.

- For `what = "summary"`, one row per requested coefficient type, with
  columns `type`, `mean_local` and `n_undefined`.

## Details

The available coefficients differ in how they measure clustering:

- `"projection"`: The ordinary local clustering coefficient of the
  unweighted clique expansion. It is the proportion of unordered pairs
  of a node's neighbours that are themselves neighbours. Any hyperedge
  can connect a pair of neighbours, so a single hyperedge with three
  members is sufficient to form a triangle.

- `"extra_overlap"`: Measures clustering between pairs of hyperedges
  containing a node. For an unordered pair of hyperedges \\e, f\\, their
  extra overlap is defined as \$\$EO(e, f) = \frac{\|N(D\_{e,f}) \cap
  D\_{f,e}\| + \|N(D\_{f,e}) \cap D\_{e,f}\|}{\|D\_{e,f}\| +
  \|D\_{f,e}\|},\qquad D\_{e,f} = e \setminus f,\$\$ where \\N(S)\\ is
  the union of the hypergraph neighbourhoods of the nodes in \\S\\.
  Extra overlap is the proportion of members belonging to exactly one of
  the two hyperedges that are connected to non-shared members of the
  other hyperedge through a third hyperedge. If \\e = f\\, extra overlap
  is defined as zero. For a node belonging to \\k\\ hyperedges, the
  local coefficient is the mean extra overlap over all \\k(k-1)/2\\
  unordered hyperedge pairs. This coefficient reduces to the ordinary
  local clustering coefficient for graphs and does not count triangles
  contained within a single hyperedge.

- `"two_node_union"`, `"two_node_min"` and `"two_node_max"`: Two-mode
  clustering coefficients based on shared hyperedge memberships. Let
  \\M(u)\\ and \\M(v)\\ be the sets of hyperedges containing nodes \\u\\
  and \\v\\, respectively. The pairwise coefficient is defined as
  \$\$cc(u, v) = \frac{\|M(u) \cap M(v)\|}{\|M(u) \cup M(v)\|}\$\$ for
  `"two_node_union"`. For `"two_node_min"` and `"two_node_max"`, the
  denominator is replaced by \\\min(\|M(u)\|, \|M(v)\|)\\ and
  \\\max(\|M(u)\|, \|M(v)\|)\\, respectively. The local coefficient of
  node \\u\\ is the mean of the pairwise coefficients over all its
  hypergraph neighbours \\v\\.

Undefined coefficients are returned as `NA`:

- `"projection"` is undefined for nodes with fewer than two neighbours
  in the clique expansion.

- `"extra_overlap"` is undefined for nodes belonging to no hyperedges.
  For nodes belonging to exactly one hyperedge, the coefficient is zero.

- `"two_node_union"`, `"two_node_min"` and `"two_node_max"` are
  undefined for nodes without neighbours.

XGI 0.10.2 returns zero instead of `NA` for undefined coefficients. The
results agree otherwise. Validation tests replace `NA` with zero before
comparing results with XGI.

The global clustering coefficient \\C_2(H)\\ is not implemented because
no independent reference implementation is available for validation.

Duplicate hyperedges are treated as distinct hyperedges, as in XGI. They
increase the hyperdegree of their members and contribute pairs with zero
extra overlap to `"extra_overlap"`.

Computing `"extra_overlap"` requires a dense hyperedge-by-hyperedge
matrix and examines every pair of intersecting hyperedges. It is
therefore intended for hypergraphs with at most a few thousand
hyperedges. The other coefficients use sparse matrix products when the
incidence matrix is sparse.

## Conditions

Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object or `n`
is not a valid count.

## See also

[`hg_assortativity()`](https://pak.dynasite.org/hypergraphs/reference/hg_assortativity.md),
[`hg_measures()`](https://pak.dynasite.org/hypergraphs/reference/hg_measures.md),
[`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md).

## Examples

``` r
groups <- data.frame(
  member = c("a", "b", "c", "a", "d", "b", "d", "c", "d", "e"),
  group  = c("g1", "g1", "g1", "g2", "g2", "g3", "g3", "g4", "g4", "g4")
)
hg <- hypergraph_membership(groups, node = "member", hyperedge = "group")
hg_transitivity(hg, type = c("projection", "extra_overlap"))
#>   node projection extra_overlap
#> 1    a  1.0000000     1.0000000
#> 2    b  1.0000000     1.0000000
#> 3    c  0.6666667     0.7500000
#> 4    d  0.6666667     0.7777778
#> 5    e  1.0000000     0.0000000
hg_transitivity(hg, type = "two_node_union", what = "summary")
#>             type mean_local n_undefined
#> 1 two_node_union  0.3305556           0
```
