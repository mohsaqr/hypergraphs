# Hypergraph modularity of a partition

Computes the modularity of a node partition in a hypergraph. Modularity
is the weighted contribution of hyperedges to communities minus the
contribution expected under a generalized Chung-Lu null model that
preserves weighted node degrees and hyperedge sizes. Only hyperedge
membership and hyperedge weights are used; incidence matrix values are
ignored.

## Usage

``` r
hg_modularity(
  hg,
  partition,
  type = c("linear", "majority", "strict"),
  edge_weights = NULL,
  what = c("score", "communities")
)
```

## Arguments

- hg:

  A `net_hg` object.

- partition:

  A node partition supplied as a data frame with a `node` column and a
  label column (`community`, `cluster`, `label` or `predicted`), a named
  vector of labels, an unnamed vector of labels in node order, or an
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  fit, whose AMI medoid is used. Every node must have a label. Repeated
  entries with the same label are treated as a single entry; conflicting
  labels raise `hypergraphs_bad_input`.

- type:

  Hyperedge weighting scheme: `"linear"` (default), `"majority"` or
  `"strict"`.

- edge_weights:

  A positive weight for each hyperedge, or a single positive value
  recycled across all hyperedges. If `NULL`, uses the window counts for
  a hypergraph created by
  [`hypergraph_window()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_window.md),
  and unit weights otherwise.

- what:

  Output to return: `"score"` (default) for the overall modularity score
  or `"communities"` for community-level contributions. The
  community-level modularity values sum to the overall score.

## Value

A base data frame. For `what = "score"`, returns one row with columns
`type`, `modularity`, `edge_contribution`, `degree_tax`,
`n_communities`, `n_edges` (the number of non-empty hyperedges) and
`total_weight`. Both `edge_contribution` and `degree_tax` are normalized
by `total_weight`, so that
`modularity = edge_contribution - degree_tax`.

For `what = "communities"`, returns one row per community with columns
`community`, `n_nodes`, `volume` (the sum of weighted node degrees),
`edge_contribution`, `degree_tax` and `modularity`. Rows are sorted by
decreasing modularity.

Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object, the
partition omits a node or contains missing or conflicting labels, the
hypergraph has no non-empty hyperedges, or `edge_weights` does not
consist of positive finite numbers of length one or the number of
hyperedges.

## Details

A hyperedge of size \\d\\ with \\c\\ nodes in its largest community
contributes \\w_e\\\omega(d, c)\\ to that community if \\c \> d/2\\,
where \\w_e\\ is the hyperedge weight. Three weighting schemes are
available, corresponding to the HyperNetX `wdc` functions:

- `"strict"`:

  Weight 1 if all nodes belong to the same community, and 0 otherwise.

- `"majority"`:

  Weight 1 if a strict majority of nodes belong to the same community,
  and 0 otherwise.

- `"linear"`:

  Weight \\c/d\\ if a strict majority of nodes belong to the same
  community, and 0 otherwise. This is the HyperNetX default.

The expected contribution for community \\A\\ (the degree tax) is
\\\sum_d W_d \sum\_{c \> d/2} \omega(d, c)\\ \mathrm{Binom}(c; d,
\mathrm{vol}(A)/\mathrm{vol}(V))\\, where \\W_d\\ is the total weight of
hyperedges of size \\d\\ and \\\mathrm{vol}\\ is the sum of weighted
node degrees. Both the observed and expected contributions are divided
by the total hyperedge weight.

## See also

[`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
with `type = "irmm"` to find a partition.

## Examples

``` r
dat <- data.frame(
  member = c("a", "b", "c", "a", "b", "c", "x", "y", "z", "x", "y", "z",
             "c", "x"),
  edge = c(rep(paste0("e", 1:4), each = 3), "e5", "e5")
)
h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
split <- data.frame(node = c("a", "b", "c", "x", "y", "z"),
                    community = c(1, 1, 1, 2, 2, 2))
hg_modularity(h, split)
#>     type modularity edge_contribution degree_tax n_communities n_edges
#> 1 linear        0.1               0.8        0.7             2       5
#>   total_weight
#> 1            5
hg_modularity(h, split, type = "strict")
#>     type modularity edge_contribution degree_tax n_communities n_edges
#> 1 strict        0.5               0.8        0.3             2       5
#>   total_weight
#> 1            5
hg_modularity(h, split, what = "communities")
#>   community n_nodes volume edge_contribution degree_tax modularity
#> 1         1       3      7               0.4       0.35       0.05
#> 2         2       3      7               0.4       0.35       0.05
```
