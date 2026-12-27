# Dual of a hypergraph

Returns the dual of a hypergraph by interchanging vertices and
hyperedges and transposing the weighted incidence matrix.

## Usage

``` r
dual_hypergraph(hg)
```

## Arguments

- hg:

  A hypergraph created by
  [`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md)
  or
  [`knn_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/knn_hypergraph.md),
  or any `net_hg` object.

## Value

A hypergraph with the transposed incidence matrix of `hg`. Sparsity and
all rows and columns are preserved. Isolated vertices become empty
hyperedges, and empty hyperedges become isolated vertices. Consequently,
taking the dual twice recovers the original incidence matrix.

For bag-based text hypergraphs (dense or sparse), the result is a
`text_hypergraph` with the opposite `nodes` setting. Otherwise, the
result is a `net_hg` object.

Hyperedge metadata (`edge_data` and window counts) is not retained
because it describes hyperedges that become vertices in the dual. The
result can be used with all `hg_*` functions.

## Details

For a bag-based
[`text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/text_hypergraph.md),
taking the dual is identical to constructing the hypergraph with the
opposite `nodes` setting. This identity is verified by tests and allows
document-level and word-level analyses to use the same constructed
hypergraph.

Duals of window-based and k-nearest neighbour hypergraphs are returned
as plain `net_hg` objects because their corpus bookkeeping does not have
a meaningful interpretation in the dual.

## Examples

``` r
hg <- text_hypergraph(c(a = "salt and soup", b = "soup and stars"))
dual <- dual_hypergraph(hg)
dual
#> Text hypergraph: 2 documents, 4 words (words as nodes, weight = n)
#> Hyperedges: 2 (documents); sizes 3-3, median 3
#>  doc  word count weight
#>    a   and     1      1
#>    a  salt     1      1
#>    a  soup     1      1
#>    b   and     1      1
#>    b  soup     1      1
#>    b stars     1      1
hg_measures(dual, what = "edges")
#>   edge size
#> 1    a    3
#> 2    b    3
```
