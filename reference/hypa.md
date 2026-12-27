# Hypergeometric anomaly detection for paths and node pairs

Identify node pairs that co-occur more or less often than expected in a
hypergraph, or paths that occur more or less often than expected in a
set of sequences. The reference distribution preserves node strengths in
expectation.

## Usage

``` r
hypa(x, ...)

# S3 method for class 'hypergraphs_hypa'
plot(x, y, top = 20L, ...)
```

## Arguments

- x:

  A hypergraph of class `net_hg`, a long event table, a wide table, a
  list of sequences or a model containing sequences. See
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md)
  for supported sequence formats.

- ...:

  Additional named arguments controlling anomaly scoring in `hypa()`.
  The plot method accepts only the arguments listed explicitly in its
  usage.

  **Arguments for both methods**

  `min_count`

  :   Minimum observed count required to flag over-representation, or
      minimum expected count required to flag under-representation. Must
      be a positive integer. Defaults to `5`.

  `alpha`

  :   Threshold for adjusted tail scores. Must be strictly between 0 and
      0.5. Defaults to `0.05`.

  `p_adjust`

  :   Multiple-testing adjustment method supported by
      [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), such
      as `"BH"` or `"none"`. Defaults to `"none"`. Adjustment is
      performed separately for each tail and path order. Because the
      strict upper tail excludes the observed count, over-representation
      flags should be interpreted as exploratory, even after adjustment.

  **Hypergraph arguments**
  ([`hypa.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hypa.net_hg.md))

  `top`

  :   Number of scored node pairs to retain, ranked from strongest to
      weakest evidence of over-representation. Use `NULL` to retain all
      scored pairs. The separate `top` argument to
      [`plot()`](https://rdrr.io/r/graphics/plot.default.html) controls
      the number of paths displayed.

  **Sequence arguments**
  ([`hypa.default()`](https://pak.dynasite.org/hypergraphs/reference/hypa.default.md))

  `order`

  :   One or more distinct positive integers specifying the path orders
      to score. The default, `2`, corresponds to paths consisting of
      three states.

  `type`

  :   Type of anomaly to display: `"all"` (default), `"over"` for
      over-represented paths or `"under"` for under-represented paths.
      Determines the default view returned by
      [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

  `order_by`

  :   Criterion used to rank anomalies: adjusted tail score (`"sig"`,
      the default), deviation in the observed-to-expected ratio
      (`"ratio"`), observed count (`"freq"`) or path name (`"path"`).

  `n`

  :   Maximum number of rows to print. Defaults to `10`. Use
      `hg_get(fit, what = "scores")` to retrieve all scored paths.

  **Long event table arguments**
  ([sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md))

  `action`

  :   Name of the column containing the observed states. Leave the
      column arguments set to `NULL` for wide tables, lists of sequences
      or models.

  `actor`

  :   Name of one or more columns identifying actors. If `NULL`, events
      are pooled across actors.

  `time`

  :   Name of the column containing timestamps, Unix times or event
      positions. The default, `NULL`, preserves the original row order.

  `session`

  :   Name of one or more columns identifying separate sessions within
      each actor. Defaults to `NULL`, which uses no session identifier.

  `time_threshold`

  :   Maximum time gap, in seconds, between consecutive events in a
      sequence. A new sequence begins when the gap exceeds this
      threshold. Defaults to `900` (15 minutes). Use `FALSE` to disable
      splitting by time gaps.

  `timezone`

  :   Time zone to use for timestamps without an explicit time zone.
      Defaults to `"UTC"`.

- y:

  Unused.

- top:

  Maximum number of anomalous paths to display in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), ordered by
  adjusted tail score, smallest first. Default `20`.

## Value

For a hypergraph of class `net_hg`, a base `data.frame` with one row per
scored node pair, containing the observed and expected co-occurrence
counts and the p-values for over- and under-representation. For sequence
inputs, an object of class `net_hypa`. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract tables of anomalous paths or all scored paths.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
HYPA results obtained from sequences returns a `ggplot` object with one
row per displayed anomalous path, up to `top` paths. For each path, a
line segment connects the expected count (open circle) to the observed
count (filled point). Counts are displayed on a square-root scale.
Over-represented and under-represented paths are distinguished by shape
and colour.

## Examples

``` r
seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
fit <- hypa(seqs, order = 2, min_count = 1, p_adjust = "BH")
hg_get(fit, what = "scores", top = 3)
#>          path   from to count expected ratio   p_value   p_under     p_over
#> 1 a -> b -> c a -> b  c     4        2     2 0.9645161 0.9645161 0.03548389
#> 2 x -> b -> d x -> b  d     4        2     2 0.9645161 0.9645161 0.03548389
#> 3 a -> b -> d a -> b  d     0        2     0 0.1100840 0.1100840 0.88991597
#>   direction p_adj_under p_adj_over order
#> 1    normal   0.9645161  0.1419356     2
#> 2    normal   0.9645161  0.1419356     2
#> 3    normal   0.4403361  0.8899160     2

events <- data.frame(id = rep(1:2, each = 12), trial = rep(1:4, each = 6),
                     step = rep(1:6, 4), state = unlist(seqs))
fit <- hypa(events, action = "state", actor = "id", session = "trial",
            time = "step", order = 2, min_count = 1)
hg_get(fit, what = "scores", top = 3)
#>          path   from to count expected ratio   p_value   p_under     p_over
#> 1 a -> b -> c a -> b  c     4        2     2 0.9645161 0.9645161 0.03548389
#> 2 x -> b -> d x -> b  d     4        2     2 0.9645161 0.9645161 0.03548389
#> 3 a -> b -> d a -> b  d     0        2     0 0.1100840 0.1100840 0.88991597
#>   direction p_adj_under p_adj_over order
#> 1      over   0.9645161 0.03548389     2
#> 2      over   0.9645161 0.03548389     2
#> 3    normal   0.1100840 0.88991597     2

h <- hypergraph_window(seqs, window = 3)
hypa(h, min_count = 1, top = 3)
#>   from to observed  expected ratio   p_under     p_over p_adjusted_under
#> 1    a  c        1 0.3333333     3 0.9761905 0.02380952        0.9761905
#> 2    d  x        1 0.3333333     3 0.9761905 0.02380952        0.9761905
#> 3    a  b        1 1.0000000     1 0.7438222 0.25617776        0.7438222
#>   p_adjusted_over anomaly
#> 1      0.02380952    over
#> 2      0.02380952    over
#> 3      0.25617776  normal
```
