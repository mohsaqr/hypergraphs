# Embedding of a higher-order network (HONEM)

Low-dimensional node embedding of a higher-order network, after the
HONEM approach of Saebi et al. (2020): exponentially decaying matrix
powers of the transition matrix over all of the network's nodes (memory
nodes such as `"a -> b"` included), followed by a truncated singular
value decomposition, one row per node. The paper instead combines
order-indexed neighbourhood matrices over the first-order states, which
it does not define precisely enough to reproduce.

## Usage

``` r
honem(hon, dim = 32L, max_power = 10L)
```

## Arguments

- hon:

  A `net_hon` from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md), or a
  square weighted adjacency matrix.

- dim:

  Integer. Embedding dimension, capped at the number of nodes minus one.
  Default `32`.

- max_power:

  Integer. Longest walk length in the neighbourhood matrix. Default
  `10`.

## Value

A `net_honem` object. Read it with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md):
the node coordinates (`what = "embeddings"`, the default) or the
variance per dimension (`"variance"`).

## References

Saebi, M., Ciampaglia, G. L., Kaplan, L. M., & Chawla, N. V. (2020).
HONEM: Learning embedding for higher order networks. *Big Data*, 8(4),
255–269.
[doi:10.1089/big.2019.0169](https://doi.org/10.1089/big.2019.0169)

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
#> 3      b -0.428539 -2.872059e-16
#> 4      c -0.366535 -4.082483e-01
#> 5      d -0.366535  4.082483e-01
#> 6      x -0.366535  4.082483e-01
#> 7 x -> b -0.428539  4.082483e-01
```
