# Permutation comparison of two groups

One verb, two comparisons, chosen by the class of `x`:

- a group model of memory networks (from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  `group`):

  the higher-order rule probabilities of two groups of sequences; see
  [`hg_compare.hypergraphs_memory_group()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.hypergraphs_memory_group.md).

- a hypergraph (`net_hg`):

  the node centralities of two groups of its hyperedges, named by a
  hyperedge attribute, with permutation p-values and cluster-bootstrap
  intervals; see
  [`hg_compare.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.net_hg.md).

Each method keeps its own arguments; passing an argument that only the
other method takes raises `hypergraphs_bad_input`.

## Usage

``` r
hg_compare(x, ...)

# Default S3 method
hg_compare(x, ...)
```

## Arguments

- x:

  A group model from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  `group`, or a `net_hg`.

- ...:

  Arguments of the method for `class(x)`.

## Value

A result object read with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md):
a `hypergraphs_comparison` for a group model, a
`hypergraphs_hg_comparison` for a hypergraph. Any other input raises
`hypergraphs_bad_input`.

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = rep(c("plan", "ask", "plan", "check", "ask", "check",
               "plan", "ask"), 4),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
hg_get(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
                  seed = 1))
#>    node  measure      high       low          diff         lower         upper
#> 1   ask   degree 1.0000000 0.5000000  5.000000e-01  5.000000e-01  5.000000e-01
#> 2 check   degree 0.5000000 0.5000000  0.000000e+00  0.000000e+00  0.000000e+00
#> 3  plan   degree 0.5000000 1.0000000 -5.000000e-01 -5.000000e-01 -5.000000e-01
#> 4   ask   clique 0.7071068 0.5000000  2.071068e-01  2.071068e-01  2.071068e-01
#> 5 check   clique 0.5000000 0.5000000 -1.110223e-16 -1.110223e-16 -1.110223e-16
#> 6  plan   clique 0.5000000 0.7071068 -2.071068e-01 -2.071068e-01 -2.071068e-01
#> 7   ask pagerank 0.4750000 0.2625000  2.125000e-01  2.125000e-01  2.125000e-01
#> 8 check pagerank 0.2625000 0.2625000  0.000000e+00  0.000000e+00  0.000000e+00
#> 9  plan pagerank 0.2625000 0.4750000 -2.125000e-01 -2.125000e-01 -2.125000e-01
#>   p_value  p_adj significant higher
#> 1    0.10 0.1500       FALSE   high
#> 2    1.00 1.0000       FALSE  equal
#> 3    0.05 0.1125       FALSE    low
#> 4    0.10 0.1500       FALSE   high
#> 5    1.00 1.0000       FALSE  equal
#> 6    0.05 0.1125       FALSE    low
#> 7    0.01 0.0450        TRUE   high
#> 8    1.00 1.0000       FALSE  equal
#> 9    0.01 0.0450        TRUE    low
```
