# Extract tables from a HYPA fit

Extract tables from a HYPA fit

## Usage

``` r
# S3 method for class 'hypergraphs_hypa'
hg_get(x, ...)

# S3 method for class 'net_hypa'
hg_get(
  x,
  what = c("anomalies", "scores", "over", "under", "pathways"),
  ...,
  type = NULL,
  order_by = NULL,
  top = NULL
)
```

## Arguments

- x:

  A `net_hypa` object returned by
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) for
  sequence data.

- ...:

  For objects returned by
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md),
  the accepted arguments are `what`, `type`, `order_by` and `top`, as
  described here. The `net_hypa` method raises a `hypergraphs_bad_input`
  error if any other arguments are supplied.

- what:

  Character string specifying the table to return: `"anomalies"` (the
  default) returns the anomalous paths selected by `type`; `"scores"`
  returns all scored paths; `"over"` and `"under"` return the paths
  flagged as over- and under-represented, respectively, with all their
  columns; and `"pathways"` returns the anomalous paths in pathway
  notation (`"a b -> c"`, where the context states precede the next
  state), as accepted by
  [`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)
  for conversion into simplices.

- type:

  Character string specifying which anomalous paths to include: `"all"`,
  `"over"` or `"under"`. Applies only when `what` is `"anomalies"` or
  `"pathways"`. Defaults to the value supplied to
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md), or
  `"all"` if none was supplied. Specifying `type` for any other table
  raises a `hypergraphs_bad_input` error.

- order_by:

  Character string specifying the sort order: `"sig"` (increasing
  adjusted tail score for the flagged direction), `"ratio"` (decreasing
  deviation from the expected count: decreasing ratio for
  over-represented paths, increasing ratio for under-represented paths,
  or decreasing absolute log ratio when both directions are included),
  `"freq"` (decreasing observed count) or `"path"` (alphabetical order).
  Defaults to the value supplied to
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md), or
  `"sig"` if none was supplied. For `what = "scores"`, `"sig"` sorts by
  the smaller of the two unadjusted tail scores, `p_under` and `p_over`,
  placing the paths with the strongest departures from the null model in
  either direction first. Specifying `order_by` with `what = "pathways"`
  raises a `hypergraphs_bad_input` error.

- top:

  Integer or `NULL`. Maximum number of rows to return after filtering
  and sorting. The default, `NULL`, returns all rows.

## Value

A data frame whose structure depends on `what`:

- `"anomalies"`:

  One row per selected anomalous path, with columns `path`, `count`,
  `expected`, `ratio`, `p_adj` (the adjusted tail score for the path's
  flagged direction), `direction` and, if multiple path orders were
  scored, `order`.

- `"scores"`, `"over"`, `"under"`:

  One row per selected path, with all columns of the fit: `path`,
  `from`, `to`, `count`, `expected`, `ratio`, `p_value` (an alias for
  `p_under`, the lower-tail probability \\P(X \le f)\\), `p_over` (the
  strict upper-tail probability \\P(X \> f)\\), `p_adj_under`,
  `p_adj_over`, `direction` (`"over"`, `"under"` or `"normal"`) and
  `order`. The `"scores"` table includes all observed paths and all
  unobserved paths permitted by the observed transitions (with `count`
  equal to zero).

- `"pathways"`:

  One row per selected anomalous path, with a single column, `pathway`.

The strict upper-tail probability excludes the observed count.
Over-representation flags should be used for screening, as discussed in
[`hypa.default()`](https://pak.dynasite.org/hypergraphs/reference/hypa.default.md).

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
fit <- hypa(seqs, order = 2, min_count = 1)
hg_get(fit, type = "over", order_by = "ratio", top = 5)
#>          path count expected ratio      p_adj direction
#> 1 a -> b -> c     4        2     2 0.03548389      over
#> 2 x -> b -> d     4        2     2 0.03548389      over
```
