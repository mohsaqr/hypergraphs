# Print a hypergraph comparison

Print a hypergraph comparison

## Usage

``` r
# S3 method for class 'hypergraphs_hg_comparison'
print(x, n = 10L, ...)
```

## Arguments

- x:

  A `hypergraphs_hg_comparison` object.

- n:

  Number of rows of the table to print. Default `10`.

- ...:

  Additional arguments (ignored).

## Value

The input `x`, invisibly.

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = rep(c("plan", "ask", "plan", "check", "ask", "check",
               "plan", "ask"), 4),
  student = rep(paste0("s", 1:4), each = 8),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
print(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
                 seed = 1), n = 5)
#> Hypergraph comparison of `level`: high (8 hyperedges) vs low (8 hyperedges)
#>   99 permutations of units; 99 of 99 bootstrap draws (95% intervals)
#>   Significant (BH, alpha = 0.05): 2 of 9 node-measure pairs
#>   node measure      high low          diff         lower         upper p_value
#>    ask  degree 1.0000000 0.5  5.000000e-01  5.000000e-01  5.000000e-01    0.10
#>  check  degree 0.5000000 0.5  0.000000e+00  0.000000e+00  0.000000e+00    1.00
#>   plan  degree 0.5000000 1.0 -5.000000e-01 -5.000000e-01 -5.000000e-01    0.05
#>    ask  clique 0.7071068 0.5  2.071068e-01  2.071068e-01  2.071068e-01    0.10
#>  check  clique 0.5000000 0.5 -1.110223e-16 -1.110223e-16 -1.110223e-16    1.00
#>   p_adj significant higher
#>  0.1500       FALSE   high
#>  1.0000       FALSE  equal
#>  0.1125       FALSE    low
#>  0.1500       FALSE   high
#>  1.0000       FALSE  equal
#> ... 4 more rows
```
