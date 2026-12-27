# Degree assortativity of a hypergraph

Measure the tendency of nodes with similar hyperdegrees to belong to the
same hyperedges. The coefficient is calculated as the correlation
between the scores of two nodes selected from each hyperedge containing
at least two members. All eligible hyperedges receive equal weight.

## Usage

``` r
hg_assortativity(hg, type = "uniform", scale = c("rank", "degree"))
```

## Arguments

- hg:

  A `net_hg` object with a dense or sparse incidence matrix.

- type:

  Character vector containing one or more of `"uniform"` (default),
  `"top_2"` and `"top_bottom"`.

- scale:

  Character string specifying the node scores: `"rank"` (default) for
  generalized Spearman correlation or `"degree"` for Pearson correlation
  of raw hyperdegrees.

## Value

A `data.frame` with one row per requested `type` and columns `type`,
`scale`, `assortativity` (a coefficient between -1 and 1, or `NA` if
undefined) and `n_edges` (the number of hyperedges containing at least
two members used in the calculation).

## Details

Three methods of selecting node pairs are available:

- `"uniform"`: Select two distinct members uniformly at random. The
  coefficient is computed exactly by taking the expectation over all
  possible pairs. Pairs are unordered, with both orders receiving equal
  weight.

- `"top_2"`: Select the two members with the highest hyperdegrees. Pairs
  are unordered.

- `"top_bottom"`: Select the members with the highest and lowest
  hyperdegrees, in that order. Measures whether the least-connected
  members of hyperedges tend to be better connected when the
  most-connected members are better connected.

The hyperdegree of a node is the number of hyperedges containing it.
With `scale = "rank"` (default), node scores are their hyperdegree ranks
among all nodes, with ties assigned average ranks. This gives a
generalized Spearman correlation coefficient. With `scale = "degree"`,
node scores are their raw hyperdegrees, giving a Pearson correlation
coefficient.

For ordinary graphs, where every hyperedge contains exactly two nodes,
all three methods select the same two members. With `type = "uniform"`
and `scale = "degree"`, the result is Newman's degree assortativity
coefficient, as verified against
[`igraph::assortativity_degree()`](https://r.igraph.org/reference/assortativity.html).

The calculation differs from the exact `degree_assortativity()`
implementation in XGI 0.10.2 in three respects:

- For `"uniform"`, each hyperedge receives equal weight rather than
  being weighted by its number of ordered member pairs, \\m(m-1)\\,
  where \\m\\ is the hyperedge size. The exact calculations therefore
  agree only for uniform hypergraphs. The XGI Monte Carlo implementation
  (`exact = FALSE`) gives equal weight to hyperedges and agrees within
  sampling error.

- For `"top_bottom"`, pairs retain the order from highest to lowest
  hyperdegree, whereas XGI includes both orders for its `"top-bottom"`
  method.

- Undefined coefficients are returned as `NA` rather than 0.

These differences have been verified by testing. The `"top_2"` method
agrees exactly with XGI when the coefficient is defined.

The coefficient is undefined and returned as `NA` when either selected
score has zero variance across hyperedges, as occurs in regular
hypergraphs.

Under random mixing, `"uniform"` has an expected value close to zero. In
contrast, `"top_2"` and `"top_bottom"` have positive expected values
because they correlate order statistics (the two highest scores, or the
highest and lowest scores), which are correlated even when members are
selected at random. Interpret these two coefficients relative to those
obtained from degree-matched random hypergraphs.

## Conditions

Raises `hypergraphs_bad_input` if `hg` is not a `net_hg` object or
contains no hyperedges with at least two members.

## See also

[`hg_degree_correlation()`](https://pak.dynasite.org/hypergraphs/reference/hg_degree_correlation.md),
[`hg_transitivity()`](https://pak.dynasite.org/hypergraphs/reference/hg_transitivity.md).

## Examples

``` r
groups <- data.frame(
  member = c("a", "b", "c", "a", "d", "b", "d", "e", "c", "d", "e", "f"),
  group  = c("g1", "g1", "g1", "g2", "g2", "g3", "g3", "g3",
             "g4", "g4", "g4", "g4")
)
hg <- hypergraph_membership(groups, node = "member", hyperedge = "group")
hg_assortativity(hg, type = c("uniform", "top_2", "top_bottom"))
#>         type scale assortativity n_edges
#> 1    uniform  rank    -0.2934132       4
#> 2      top_2  rank    -0.6000000       4
#> 3 top_bottom  rank    -0.3333333       4
```
