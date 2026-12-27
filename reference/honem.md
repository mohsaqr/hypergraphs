# Compute a higher-order network embedding (HONEM)

Computes a low-dimensional embedding of the nodes in a higher-order
network. A neighbourhood matrix is constructed by combining powers of
the transition matrix with exponentially decreasing weights. Truncated
singular value decomposition is then used to obtain an embedding with
one row per node.

## Usage

``` r
honem(hon, dim = 32L, max_power = 10L)
```

## Arguments

- hon:

  A `net_hon` object returned by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md), or a
  square weighted adjacency matrix.

- dim:

  Integer. Number of embedding dimensions, limited to the number of
  nodes minus one. Defaults to `32`.

- max_power:

  Integer. Controls the maximum walk length included in the
  neighbourhood matrix. Walks of lengths 1 through `max_power + 1` are
  included. Defaults to `10`.

## Value

A `net_honem` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the node coordinates (`what = "embeddings"`, the default) or
the variance associated with each dimension (`what = "variance"`).

## Details

The implementation operates on all network nodes, including memory nodes
such as `"a -> b"`. It differs from the original HONEM formulation, in
which order-specific neighbourhood matrices are combined over
first-order states. Those matrices are not specified in sufficient
detail to reproduce the original formulation.

## See also

[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
emb <- honem(hon(seqs, max_order = 2), dim = 2)
hg_get(emb)
#>     node      dim1          dim2
#> 1      a -0.366535 -4.082483e-01
#> 2 a -> b -0.428539 -4.082483e-01
#> 3      b -0.428539 -7.424642e-16
#> 4      c -0.366535 -4.082483e-01
#> 5      d -0.366535  4.082483e-01
#> 6      x -0.366535  4.082483e-01
#> 7 x -> b -0.428539  4.082483e-01
```
