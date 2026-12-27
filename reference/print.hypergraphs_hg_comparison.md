# Print a hypergraph comparison

Print a hypergraph comparison

## Usage

``` r
# S3 method for class 'hypergraphs_hg_comparison'
print(x, n = 10L, ...)
```

## Arguments

- x:

  An object of class `hypergraphs_hg_comparison`.

- n:

  Number of rows of the comparison table to print. Defaults to `10`.

- ...:

  Additional arguments. Ignored.

## Value

The input object `x`, invisibly.

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
           "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
           "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
           "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
  student = rep(paste0("s", 1:4), each = 8),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
print(hg_compare(messages, group = "level", n_perm = 99, n_boot = 99,
                 seed = 1), n = 5)
#> Hypergraph comparison of `level`: high (8 hyperedges) vs low (8 hyperedges)
#>   99 permutations of units; 99 of 99 bootstrap draws (95% intervals)
#>   Significant (BH, alpha = 0.05): 2 of 9 node-measure pairs
#>   node measure      high       low       diff       lower      upper p_value
#>    ask  degree 1.0000000 0.3750000  0.6250000  0.33333333  0.9000000    0.04
#>  check  degree 0.5000000 0.6250000 -0.1250000 -0.54738095  0.3957341    1.00
#>   plan  degree 0.5000000 1.0000000 -0.5000000 -0.85714286 -0.1535714    0.09
#>    ask  clique 0.7071068 0.3638034  0.3433033  0.07465125  0.6290199    0.04
#>  check  clique 0.5000000 0.6063391 -0.1063391 -0.38417092  0.2870622    0.29
#>      p_adj significant higher
#>  0.0900000       FALSE   high
#>  1.0000000       FALSE    low
#>  0.1350000       FALSE    low
#>  0.0900000       FALSE   high
#>  0.3728571       FALSE    low
#> ... 4 more rows
```
