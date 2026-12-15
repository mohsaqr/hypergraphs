# Y, T and O motif census with a hypergraph configuration null

Counts the three possible induced four-node motifs in a simple 3-uniform
hypergraph: Y contains two of the four possible triples, T contains
three, and O contains all four. Repeated identical hyperedges are
collapsed for the motif census, matching HypergraphX 1.5. The null
repeatedly reshuffles pairs of equal-size hyperedges while preserving
every node degree and edge cardinality before duplicate-edge collapse.

## Usage

``` r
hg_motifs(
  hg,
  n = 1000L,
  seed = NULL,
  what = c("test", "counts", "draws"),
  alternative = c("two_sided", "greater", "less"),
  start = NULL,
  end = NULL,
  step = NULL,
  window = NULL,
  at = NULL,
  snapshot_mode = c("active", "cumulative"),
  multiedges = TRUE
)

# S3 method for class 'hypergraphs_motifs'
hg_get(x, what = c("test", "draws"), ...)

# S3 method for class 'hypergraphs_motifs'
print(x, n = 10L, ...)

# S3 method for class 'hypergraphs_motifs'
plot(x, motif = c("Y", "T", "O"), ...)
```

## Arguments

- hg:

  A 3-uniform `net_hg` or a
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md).

- n:

  Number of configuration-model draws. The paper uses 1000. For
  [`print()`](https://rdrr.io/r/base/print.html): the number of rows of
  the test table shown (default `10`).

- seed:

  `NULL` (default: the current random stream) or one whole number for
  the null draws; the caller's RNG state is restored on exit. A temporal
  input seeds snapshot `i` with `seed + i - 1`. Any other value raises
  `hypergraphs_bad_input`.

- what:

  For `hg_motifs()`, choose `"test"` (observed and null summaries, the
  default), `"counts"` (observed counts only) or `"draws"` (all null
  counts). On a fitted test,
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  accepts `"test"` (default) or `"draws"`.

- alternative:

  Direction of the empirical permutation test: `"two_sided"` (default),
  `"greater"` or `"less"`.

- start, end:

  Bounds of the measured period, as numbers on the hypergraph's clock or
  dates for a calendar hypergraph. Default: the observation window.

- step:

  How often to measure, in the hypergraph's time unit. `NULL` (default)
  measures at every event time.

- window:

  How much time each measurement covers. Defaults to `step` when a step
  is given (a partition of the period) and to `0` otherwise (a point
  sample); larger than `step` gives a rolling window; `"all"` measures
  the whole period as one window.

- at:

  Instants to measure instead of a grid; may be a vector.

- snapshot_mode:

  For temporal input, count memberships active in each window
  (`"active"`, default) or include earlier memberships (`"cumulative"`).
  Use `start`, `end`, `step`, `window` and `at` as in
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md).
  Omit the time settings for a static hypergraph.

- multiedges:

  Keep distinct edge identities with identical member sets? `TRUE`
  matches a multi-hypergraph; `FALSE` collapses them to one edge and
  records their counts in `edge_multiplicity`.

- x:

  A `hypergraphs_motifs` test table.

- ...:

  For
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
  leave empty. Unknown arguments raise `hypergraphs_bad_input`. Other
  methods on this page ignore extras.

- motif:

  Which motif's null distribution to draw: `"Y"` (default), `"T"` or
  `"O"`.

## Value

A tidy data frame. The test table has one row per motif: `motif`,
`count` (observed), `expected` and `null_sd` (mean and standard
deviation of the null counts), `z`, `p_value` (empirical), `delta`
(relative abundance), `normalized_delta` (the motif profile used by
HypergraphX), `n_null` (null draws) and `method`. Temporal input adds a
leading `time` column, the snapshot time: a date for a calendar
hypergraph, the number on its clock otherwise.

For
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
the test table (`what = "test"`) or every null count (`what = "draws"`,
columns `run`, `motif`, `count`) as a plain data.frame.

For [`print()`](https://rdrr.io/r/base/print.html), `x`, invisibly.

For `plot`, a ggplot object: the null distribution of the motif count as
a histogram with the observed count as a vertical line and the z-score
annotated (the paper's Figure 7).

## References

Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs.
*Philosophical Transactions of the Royal Society A*, 382(2270),
20230141.
[doi:10.1098/rsta.2023.0141](https://doi.org/10.1098/rsta.2023.0141)

## Examples

``` r
dat <- data.frame(
  member = c(1, 2, 3, 1, 2, 4), edge = rep(c("e1", "e2"), each = 3)
)
h <- hypergraph_membership(dat, node = "member", hyperedge = "edge")
hg_motifs(h, what = "counts")
#>   motif count
#> 1     Y     1
#> 2     T     0
#> 3     O     0
```
