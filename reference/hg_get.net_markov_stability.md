# Extract tables from a Markov stability analysis

Extract tables from a Markov stability analysis

## Usage

``` r
# S3 method for class 'net_markov_stability'
hg_get(
  x,
  what = c("states", "passage_time", "stationary"),
  ...,
  sort_by = NULL,
  decreasing = TRUE,
  from = NULL,
  to = NULL,
  top = NULL
)

# S3 method for class 'net_markov_stability_group'
hg_get(
  x,
  what = c("states", "passage_time", "stationary"),
  ...,
  sort_by = NULL,
  decreasing = TRUE,
  from = NULL,
  to = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `net_markov_stability` object returned by
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md),
  or a `net_markov_stability_group` object returned when the input is a
  `netobject_group`.

- what:

  Character string specifying the table to return: `"states"` (the
  default) for state-level statistics, `"passage_time"` for passage
  times between ordered pairs of states, or `"stationary"` for the
  stationary distribution and return times.

- ...:

  Must be empty. Unknown arguments raise `hypergraphs_bad_input`.

- sort_by:

  A column name of the selected table by which to sort the rows, or
  `NULL` (the default) to retain their construction order.

- decreasing:

  Logical. If `TRUE` (the default), sort in decreasing order; otherwise,
  sort in increasing order. Ties are resolved by sorting in ascending
  order of `state`, or of `from` followed by `to` for the passage time
  table, whichever direction `decreasing` sets.

- from, to:

  Character vectors specifying the origin and destination states,
  respectively, when `what = "passage_time"`. The default, `NULL`,
  includes all states. Supplying either argument for another table, or
  specifying a state not present in the chain, raises
  `hypergraphs_bad_input`.

- top:

  Integer specifying the maximum number of rows to return, or `NULL` to
  return all rows. Applied after table selection, filtering and sorting.

## Value

A base `data.frame` with columns depending on `what`:

- `"states"`:

  One row per state, with columns `state`, `persistence`, `stationary`,
  `return_time`, `sojourn_time`, `avg_time_to_others` and
  `avg_time_from_others`. Values are returned as stored by the
  estimator, with probabilities rounded to four decimal places and times
  to two.

- `"passage_time"`:

  One row per ordered pair of states, with columns `from`, `to` and
  `steps`.

- `"stationary"`:

  One row per state, with columns `state`, `stationary` and
  `return_time`.

Values in the passage time and stationary distribution tables are
unrounded.

For a `net_markov_stability_group` object, the tables for individual
groups are combined row-wise, with `group` as the first column.
Filtering by `from` and `to` and sorting by `sort_by` are performed
within each group. The `top` argument applies to the combined table.

## Examples

``` r
P <- matrix(c(0.5, 0.3, 0.2,
              0.2, 0.5, 0.3,
              0.1, 0.4, 0.5), 3, 3, byrow = TRUE,
            dimnames = list(c("A", "B", "C"), c("A", "B", "C")))
ms <- hg_markov_stability(P)
hg_get(ms, sort_by = "stationary")
#>   state persistence stationary return_time sojourn_time avg_time_to_others
#> 1     B         0.5     0.4182        2.39            2               4.92
#> 2     C         0.5     0.3455        2.89            2               4.77
#> 3     A         0.5     0.2364        4.23            2               3.63
#>   avg_time_from_others
#> 1                 2.83
#> 2                 3.95
#> 3                 6.54
hg_get(ms, what = "passage_time", from = "A")
#>   from to    steps
#> 1    A  A 4.230769
#> 2    A  B 3.043478
#> 3    A  C 4.210526
hg_get(ms, what = "stationary")
#>   state stationary return_time
#> 1     A  0.2363636    4.230769
#> 2     B  0.4181818    2.391304
#> 3     C  0.3454545    2.894737
```
