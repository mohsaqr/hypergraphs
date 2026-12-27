# Detect path anomalies (HYPA) in sequences

The sequence method of
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
constructs a De Bruijn graph of order `order` from the input sequences
and evaluates every possible path of `order + 1` states. This includes
both observed paths and unobserved paths permitted by the observed
transitions. Path counts are evaluated against a hypergeometric null
model whose propensities are fitted so that the expected counts preserve
the in-strength and out-strength of each De Bruijn graph node.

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

  Sequences in any format described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long event table whose state column is named with `action`, a wide
  data frame, a list of vectors, or a model object containing its
  sequences.

- order:

  An integer or integer vector specifying the orders of the De Bruijn
  graphs. Default `2`.

- alpha:

  Threshold for classifying anomalous paths, strictly between 0 and 0.5.
  Default `0.05`.

- min_count:

  A single whole number greater than or equal to 1. An over-represented
  path must have an observed count of at least `min_count`, whereas an
  under-represented path must have an expected count of at least
  `min_count`. Thus, a path that is never observed can still be
  classified as under-represented. Default `5`.

- p_adjust:

  Method for multiple testing adjustment. Any method supported by
  [stats::p.adjust](https://rdrr.io/r/stats/p.adjust.html), or `"none"`
  (default), which compares the unadjusted tail probabilities directly
  with `alpha`. Adjustments are applied separately to each tail and each
  order across all possible paths. The strict upper tail excludes the
  observed count. For discrete counts, this can result in too many paths
  being flagged under the null model. Consequently, `"BH"` does not
  guarantee false discovery rate control for over-represented paths.

- type:

  Which anomalous paths to display: `"all"` (default) for both
  directions, `"over"` for over-represented paths, or `"under"` for
  under-represented paths.

- order_by:

  How to order the displayed paths: `"sig"` (default) sorts by the
  adjusted tail score for the flagged direction, smallest first;
  `"ratio"` sorts by the observed-to-expected count ratio, highest first
  for over-represented paths and lowest first for under-represented
  paths; `"freq"` sorts by observed count, highest first; and `"path"`
  sorts paths alphabetically.

- n:

  Maximum number of rows to print for the selected view. Default `10`.
  When `type = "all"`, the limit applies to both directions combined.
  Use `print(fit, n = NULL)` to retain the limit specified in
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md). To
  limit the number of rows returned by
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  use its `top` argument.

- action:

  Name of the column containing the observed states in a long event
  table. Leave the column arguments at `NULL` when supplying a wide data
  frame, a list, or a model object.

- actor:

  Column name or names identifying actors. If `NULL`, the default,
  events are pooled across actors.

- time:

  Name of the column containing timestamps, Unix times, or positions. If
  `NULL`, the default, the original row order is used.

- session:

  Column name or names identifying sessions within each actor. If
  `NULL`, the default, no session identifier is used.

- time_threshold:

  Maximum time gap, in seconds, between consecutive events in a
  sequence. A longer gap starts a new sequence. Defaults to `900` (15
  minutes). Set to `FALSE` to disable splitting by time gaps.

- timezone:

  Time zone to use for timestamps without time zone information.
  Defaults to `"UTC"`.

- ...:

  Additional arguments. Must be empty when calling
  [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) on
  sequences. The pair filter `top` is not supported and raises a
  `hypergraphs_bad_input` error. Extra arguments to
  [`print()`](https://rdrr.io/r/base/print.html) are ignored.

## Value

An object of class `net_hypa`, which also inherits from
`cograph_network`. Its print method displays the selected anomalous
paths. The arguments `type`, `order_by` and `n` control the printed
output without affecting which paths are scored. The arguments `type`
and `order_by` also determine the default view returned by
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

All possible paths are scored. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to retrieve anomalous paths (`what = "anomalies"`, the default), all
scored paths (`"scores"`), over-represented paths (`"over"`),
under-represented paths (`"under"`), or anomalous paths represented as
pathways (`"pathways"`).

## Details

Paths that occur more or less frequently than expected under the null
model are classified as over-represented or under-represented,
respectively. A path is classified as under-represented if the lower
tail probability \\P(X \le f)\\ for its observed count \\f\\, adjusted
according to `p_adjust`, is below `alpha`. Otherwise, it is classified
as over-represented if the adjusted strict upper tail probability \\P(X
\> f)\\ is below `alpha`. Both classifications are subject to the
minimum count requirements specified by `min_count`.

## See also

[`hypa.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hypa.net_hg.md)
for applying the same null model to hypergraph co-occurrences.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
fit <- hypa(seqs, order = 2, min_count = 1, type = "over")
fit
#> Path anomalies (HYPA, order 2): 2 of 8 paths anomalous at alpha = 0.05
#>   (2 over, 0 under; p-values not adjusted)
#>         path count expected ratio      p_adj direction
#>  a -> b -> c     4        2     2 0.03548389      over
#>  x -> b -> d     4        2     2 0.03548389      over
hg_get(fit)
#>          path count expected ratio      p_adj direction
#> 1 a -> b -> c     4        2     2 0.03548389      over
#> 2 x -> b -> d     4        2     2 0.03548389      over
```
