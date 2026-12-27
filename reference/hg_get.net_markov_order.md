# Extract tables from a Markov order test

Extract tables from a Markov order test

## Usage

``` r
# S3 method for class 'net_markov_order'
hg_get(x, what = c("orders", "null"), ..., top = NULL)
```

## Arguments

- x:

  A `net_markov_order` object returned by
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md).

- what:

  Character string specifying the table to return. `"orders"` (the
  default) returns the test results for each candidate order. `"null"`
  returns the corresponding permutation null distribution.

- ...:

  Must be empty. Unrecognized arguments raise a `hypergraphs_bad_input`
  error.

- top:

  Integer or `NULL`. Number of rows to retain from the beginning of the
  table. Defaults to `NULL`, which retains all rows.

## Value

A data frame. For `what = "orders"`, the data frame contains one row per
candidate order and the following columns: `order`, `log_likelihood`,
`aic`, `bic`, `df`, `g2` (the likelihood-ratio statistic comparing the
candidate order with the preceding order), `p_value` (the permutation
p-value), `p_asymptotic` (the chi-squared p-value) and `significant`.
For `what = "null"`, the data frame contains one row per permutation
replicate and the columns `order`, `replicate` and `g2` (the
likelihood-ratio statistic for the replicate under the null hypothesis).

## Examples

``` r
seqs <- list(c("a", "b", "a", "c", "a", "b"), c("b", "a", "c", "a", "b", "a"))
fit <- markov_order(seqs, max_order = 2L, n_perm = 20L, seed = 1L)
hg_get(fit)
#>   order log_likelihood      aic      bic df        g2    p_value p_asymptotic
#> 1     0     -12.136851 28.27370 29.24352 NA        NA         NA           NA
#> 2     1      -5.156818 16.31364 17.76836  4 13.862944 0.04761905  0.007745578
#> 3     2      -2.302585 14.60517 17.02970  1  5.545177 0.52380952  0.018531678
#>   significant
#> 1          NA
#> 2        TRUE
#> 3       FALSE
hg_get(fit, what = "null", top = 5)
#>   order replicate       g2
#> 1     1         1 3.452185
#> 2     1         2 1.726092
#> 3     1         3 3.452185
#> 4     1         4 7.271270
#> 5     1         5 4.498681
```
