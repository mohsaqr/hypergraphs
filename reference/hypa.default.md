# Path anomalies (HYPA) in sequences

The sequence method of
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md).
Builds the De Bruijn graph of order `order` from the sequences and
scores every possible path of `order + 1` states (every observed path,
plus every unobserved path that the observed transitions permit) against
a hypergeometric null whose propensities are fitted so that the expected
counts preserve the in- and out-strength of every De Bruijn node (LaRock
et al. 2020). Paths observed far more often than the null predicts are
over-represented, far less often under-represented. A path is
under-represented when the lower tail \\P(X \le f)\\ of its observed
count \\f\\, adjusted by `p_adjust`, is below `alpha`, and otherwise
over-represented when the strict upper tail \\P(X \> f)\\, adjusted the
same way, is below `alpha`.

## Usage

``` r
# Default S3 method
hypa(
  x,
  order = 2L,
  alpha = 0.05,
  min_count = 5L,
  p_adjust = "none",
  type = c("all", "over", "under"),
  order_by = c("sig", "ratio", "freq", "path"),
  n = 10L,
  action = NULL,
  actor = NULL,
  time = NULL,
  session = NULL,
  time_threshold = 900,
  timezone = "UTC",
  ...
)

# S3 method for class 'hypergraphs_hypa'
print(x, n = NULL, ...)
```

## Arguments

- x:

  Sequences in any form described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table (with `action`), a wide data.frame, a list of
  vectors, or a model object carrying its sequences.

- order:

  Integer (or integer vector) of De Bruijn orders. Default `2`.

- alpha:

  Screening threshold for the anomaly labels, in (0, 0.5). Default
  `0.05`.

- min_count:

  Single whole number \>= 1. A path is over-represented only if it is
  observed at least `min_count` times and under-represented only if it
  is expected at least `min_count` times, so a path that never occurs
  can still be under-represented. Default `5`.

- p_adjust:

  Multiplicity correction: any
  [stats::p.adjust](https://rdrr.io/r/stats/p.adjust.html) method or
  `"none"`. Default `"none"`: LaRock et al. (2020) classify against
  `alpha` without correction. Adjustments apply separately to each tail
  within each order over every possible path. The strict upper tail
  excludes the observed count. For discrete counts this can yield too
  many flags under the null, so `"BH"` does not guarantee false
  discovery rate control for over-represented paths.

- type:

  Which anomalous paths the printed result lists: `"all"` (default),
  `"over"` (paths observed more often than expected) or `"under"` (less
  often).

- order_by:

  How the printed paths are ordered: `"sig"` (default, smallest adjusted
  tail score for the flagged direction first), `"ratio"` (largest
  deviation first: highest observed/expected ratio for over-represented
  paths, lowest for under-represented ones), `"freq"` (most observed
  first) or `"path"` (alphabetical).

- n:

  Maximum number of rows printed for the selected view (default `10`).
  With `type = "all"`, the limit applies across both directions.
  `print(fit, n = NULL)` uses the limit set in
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md).
  Set `top` in
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  to limit the returned rows.

- action:

  For a long event table, name the column of observed states. Leave the
  column arguments `NULL` for wide tables, lists or models.

- actor:

  Column name or names identifying an actor. With `NULL`, events are
  pooled across actors.

- time:

  Column of timestamps, Unix times or positions. The default `NULL`
  keeps row order.

- session:

  Column name or names that separate sessions within each actor. The
  default `NULL` uses no session identifier.

- time_threshold:

  Start a sequence when a time gap exceeds this many seconds. The
  default is `900` (15 minutes). Use `FALSE` to disable gap splitting.

- timezone:

  Time zone for timestamps that lack one. The default is `"UTC"`.

- ...:

  Leave empty for
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) on
  sequences. The pair filter `top` raises `hypergraphs_bad_input` here.
  [`print()`](https://rdrr.io/r/base/print.html) ignores extra
  arguments.

## Value

A `net_hypa` object (also a `cograph_network`) that prints the selected
anomalous paths. `type`, `order_by` and `n` change only what is printed.
`type` and `order_by` also set the default view for
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).
Every path is scored. Read the tables with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md):
the anomalous paths (`what = "anomalies"`, the default), every scored
path (`"scores"`), the over- or under-represented ones (`"over"`,
`"under"`), or the anomalous paths as pathways (`"pathways"`).

## References

LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
and Schweitzer, F. (2020). HYPA: Efficient detection of path anomalies
in time series data on networks. *Proceedings of the 2020 SIAM
International Conference on Data Mining*, 460-468.
[doi:10.1137/1.9781611976236.52](https://doi.org/10.1137/1.9781611976236.52)

## See also

[`hypa.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hypa.net_hg.md)
for the same null on hypergraph co-occurrence.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
fit <- hypa(seqs, order = 2, min_count = 1, type = "over")
fit
#> Path anomalies (HYPA, order 2): 2 of 8 paths anomalous at alpha = 0.05 (2 over, 0 under, none)
#>         path count expected ratio      p_adj direction
#>  a -> b -> c     4        2     2 0.03548389      over
#>  x -> b -> d     4        2     2 0.03548389      over
hg_get(fit)
#>          path count expected ratio      p_adj direction
#> 1 a -> b -> c     4        2     2 0.03548389      over
#> 2 x -> b -> d     4        2     2 0.03548389      over
```
