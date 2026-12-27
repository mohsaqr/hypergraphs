# Extract a persistence landscape as a table

Extract a persistence landscape as a table

## Usage

``` r
# S3 method for class 'persistence_landscape'
hg_get(x, what = "landscape", ..., k = NULL, top = NULL)
```

## Arguments

- x:

  A `persistence_landscape` object returned by
  [`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md).

- what:

  The table to extract. The only supported value is `"landscape"`.

- ...:

  Unused. Unknown arguments raise `hypergraphs_bad_input`.

- k:

  Integer specifying the landscape level to retain, or `NULL` to retain
  all levels.

- top:

  Integer specifying the maximum number of rows to return after
  filtering by `k`. The default, `NULL`, returns all remaining rows.

## Value

A data frame with one row per landscape level and grid point, containing
the columns `k` (landscape level), `t` (filtration value), and `value`
(landscape height).

## Examples

``` r
set.seed(1)
w <- matrix(runif(36), 6, 6, dimnames = list(letters[1:6], letters[1:6]))
w <- (w + t(w)) / 2
diag(w) <- 0
pl <- hg_landscape(hg_homology(w, n_steps = 10),
                            dimension = 0)
hg_get(pl, k = 1, top = 5)
#>   k         t        value
#> 1 1 0.5838612 0.0000000000
#> 2 1 0.5846595 0.0007983042
#> 3 1 0.5854578 0.0015966085
#> 4 1 0.5862561 0.0023949127
#> 5 1 0.5870544 0.0031932170
```
