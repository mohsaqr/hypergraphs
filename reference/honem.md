# Compute a higher-order network embedding (HONEM)

Computes a low-dimensional embedding of the nodes in a higher-order
network. A neighborhood matrix is constructed by combining powers of the
transition matrix with exponentially decreasing weights. Truncated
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

  Integer. Controls the maximum walk length included in the neighborhood
  matrix. Walks of lengths 1 through `max_power + 1` are included.
  Defaults to `10`.

## Value

A `net_honem` object. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the node coordinates (`what = "embeddings"`, the default) or
the variance associated with each dimension (`what = "variance"`).

## Details

The implementation operates on all network nodes, including memory nodes
such as `"a -> b"`. It differs from the original HONEM formulation, in
which order-specific neighborhood matrices are combined over first-order
states. Those matrices are not specified in sufficient detail to
reproduce the original formulation.

## See also

[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)

## Examples

``` r
emb <- honem(hon(ring_sequences, max_order = 2), dim = 2)
head(hg_get(emb))
#>         node       dim1       dim2
#> 1       p1_1 -0.1677482 -0.2145834
#> 2 p1_1 -> s1 -0.2268539 -0.2803414
#> 3 p1_1 -> s2 -0.2254194 -0.2754817
#> 4       p1_2 -0.1616274 -0.2064707
#> 5 p1_2 -> s1 -0.2185804 -0.2687612
#> 6 p1_2 -> s2 -0.2199620 -0.2646492
```
