# Extract tables from a grouped Markov order test

Combines the test tables from all groups into a single data frame, with
a `group` column identifying the group to which each row belongs. This
is the supported method for extracting results from a
`net_markov_order_group` object. Unlike the print method, which displays
each group separately, it provides a single table suitable for
comparisons across groups.

## Usage

``` r
# S3 method for class 'net_markov_order_group'
hg_get(x, what = c("orders", "null"), ..., top = NULL)
```

## Arguments

- x:

  A `net_markov_order_group` object returned by
  [`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)
  when applied to a `netobject_group` object.

- what:

  Character string specifying the table to return. `"orders"` (the
  default) returns one row per group and order. `"null"` returns the
  permutation null draws, with one row per group, order and replicate.

- ...:

  Must be empty. Unrecognised arguments raise a `hypergraphs_bad_input`
  error.

- top:

  Number of rows to retain from the beginning of the resulting table.
  Applied after all other processing.

## Value

A base `data.frame`. For `what = "orders"`, the data frame contains one
row per group and order, with `group` as the first column, followed by
the columns described in
[`hg_get.net_markov_order()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_markov_order.md).
For `what = "null"`, it contains one row per group, order and replicate,
with columns `group`, `order`, `replicate` and `g2`. If the group is
empty, a zero-row data frame with the corresponding columns is returned.

## Examples

``` r
seqs <- list(c("a", "b", "a", "c"), c("b", "a", "c", "a"))
fit <- markov_order(seqs, max_order = 2L, n_perm = 20L, seed = 1L)
hg_get(fit)
#>   order log_likelihood      aic      bic df       g2   p_value p_asymptotic
#> 1     0      -8.317766 20.63553 20.79442 NA       NA        NA           NA
#> 2     1      -3.988984 13.97797 14.21629  4 8.317766 0.3333333   0.08060755
#> 3     2      -3.178054 16.35611 16.75332  0 0.000000        NA           NA
#>   significant
#> 1          NA
#> 2       FALSE
#> 3       FALSE
```
