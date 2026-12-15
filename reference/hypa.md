# Hypergeometric anomalies of paths or of co-occurring node pairs

Find node pairs that occur together unusually often or rarely in a
hypergraph, or paths with unusual counts in sequences. The reference
distribution preserves node strengths in expectation.

## Usage

``` r
hypa(x, ...)

# S3 method for class 'hypergraphs_hypa'
plot(x, y, top = 20L, ...)
```

## Arguments

- x:

  A hypergraph (`net_hg`), a long event table, a wide table, a list of
  sequences or a model carrying sequences. See
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md).

- ...:

  Named scoring options for `hypa()`. The plot method accepts only the
  explicit arguments shown in Usage.

  **Both inputs**

  `min_count`

  :   Minimum observed count for an over-representation flag or expected
      count for an under-representation flag (positive integer, default
      `5`).

  `alpha`

  :   Threshold for adjusted tail scores, strictly between 0 and 0.5
      (default `0.05`).

  `p_adjust`

  :   A [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
      method such as `"BH"` or `"none"` (default). Adjustment is
      separate for each tail and each path order. The strict upper tail
      excludes the observed count, so even adjusted over-representation
      flags are exploratory.

  **Hypergraph pairs**
  ([`hypa.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hypa.net_hg.md))

  `top`

  :   Number of scored pairs to keep, strongest evidence of
      over-representation first. `NULL` keeps every scored pair. The
      separate `top` argument to
      [`plot()`](https://rdrr.io/r/graphics/plot.default.html) limits
      the displayed paths.

  **Sequence paths**
  ([`hypa.default()`](https://pak.dynasite.org/hypergraphs/reference/hypa.default.md))

  `order`

  :   One or more distinct positive integers. Order `2` (default) scores
      paths of three states.

  `type`

  :   Show `"all"` anomalies (default), `"over"` or `"under"`. This sets
      the default view for
      [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md).

  `order_by`

  :   Rank anomalies by adjusted tail score (`"sig"`, default),
      deviation in observed-to-expected ratio (`"ratio"`), observed
      count (`"freq"`) or path name (`"path"`).

  `n`

  :   Maximum rows to print (default `10`). Read every scored path with
      `hg_get(fit, what = "scores")`.

  **Long event tables**
  ([sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md))

  `action`

  :   For a long event table, name the column of observed states. Leave
      the column arguments `NULL` for wide tables, lists or models.

  `actor`

  :   Column name or names identifying an actor. With `NULL`, events are
      pooled across actors.

  `time`

  :   Column of timestamps, Unix times or positions. The default `NULL`
      keeps row order.

  `session`

  :   Column name or names that separate sessions within each actor. The
      default `NULL` uses no session identifier.

  `time_threshold`

  :   Start a sequence when a time gap exceeds this many seconds. The
      default is `900` (15 minutes). Use `FALSE` to disable gap
      splitting.

  `timezone`

  :   Time zone for timestamps that lack one. The default is `"UTC"`.

- y:

  Unused.

- top:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  number of anomalous paths to plot, with the smallest adjusted tail
  scores first. Default `20`.

## Value

For a `net_hg`, a base `data.frame` with one row per scored node pair,
its observed and expected co-occurrence and the over- and
under-representation p-values (see
[`hypa.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hypa.net_hg.md)).
For sequences, a `net_hypa` object whose tables, the anomalous paths and
every scored path, are read with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
(see
[`hypa.default()`](https://pak.dynasite.org/hypergraphs/reference/hypa.default.md)).

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a HYPA on
sequences returns a ggplot with one row per flagged path among the first
`top`. A segment connects the count the null model expects (open circle)
to the observed count (filled point), on a square-root axis, with over-
and under-represented paths told apart by shape and colour.

## References

LaRock, T., Nanumyan, V., Scholtes, I., Casiraghi, G., Eliassi-Rad, T.,
and Schweitzer, F. (2020). HYPA: Efficient detection of path anomalies
in time series data on networks. *Proceedings of the 2020 SIAM
International Conference on Data Mining*, 460-468.
[doi:10.1137/1.9781611976236.52](https://doi.org/10.1137/1.9781611976236.52)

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
