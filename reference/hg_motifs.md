# Hypergraph motif counts and configuration model tests

Counts the Y, T and O induced four-node motifs in a simple 3-uniform
hypergraph. Of the four possible three-node hyperedges on a set of four
nodes, motif Y contains two, motif T contains three and motif O contains
all four.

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

  A 3-uniform `net_hg` object or a
  [`hypergraph_temporal()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph_temporal.md)
  object.

- n:

  Number of configuration model draws. The original analysis used 1000
  draws. For [`print()`](https://rdrr.io/r/base/print.html), the number
  of rows of the test table to display (default `10`).

- seed:

  A single whole number specifying the random seed for the null model
  draws, or `NULL` (default) to use the current random number stream.
  The caller's random number generator state is restored on exit. For
  temporal input, snapshot `i` uses `seed + i - 1` when a seed is
  supplied. Invalid values raise `hypergraphs_bad_input`.

- what:

  For `hg_motifs()`, the output to return: `"test"` (default) for
  observed counts and null model summaries, `"counts"` for observed
  counts only, or `"draws"` for all null model counts. For a fitted
  test,
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  accepts `"test"` (default) or `"draws"`.

- alternative:

  Alternative hypothesis for the empirical permutation test:
  `"two_sided"` (default), `"greater"` or `"less"`.

- start, end:

  Start and end of the measurement period, given as numbers on the
  hypergraph's time scale or as dates for a calendar hypergraph.
  Defaults to the observation period.

- step:

  Interval between consecutive measurements, expressed in the
  hypergraph's time unit. The default, `NULL`, selects event times.

- window:

  Width of each measurement window. Defaults to `step` when specified,
  partitioning the measurement period into consecutive windows, and to
  `0` otherwise, producing point-in-time snapshots. A width greater than
  `step` produces overlapping rolling windows. Use `"all"` to measure
  the entire period in a single window.

- at:

  A single time value or a vector of time values specifying the
  measurement times instead of a measurement grid.

- snapshot_mode:

  For temporal input, use memberships active within each window
  (`"active"`, default) or include earlier memberships (`"cumulative"`).
  The arguments `start`, `end`, `step`, `window` and `at` are
  interpreted as in
  [`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md).
  Omit the time arguments for a static hypergraph.

- multiedges:

  Logical. If `TRUE`, retain distinct hyperedges with identical member
  sets, as in a multi-hypergraph. If `FALSE`, combine them into a single
  hyperedge, named after the first of them. The number of hyperedges it
  replaces is the column `multiplicity` of
  `hg_get(snapshot, what = "edges")`. A hyperedge that is combined with
  no other keeps its membership weights; in a combined hyperedge the
  weight of a member is the mean of its weights in the hyperedges it
  replaces, so the snapshot of an unweighted hypergraph is unweighted.

- x:

  A `hypergraphs_motifs` test table.

- ...:

  Additional arguments. Must be empty for
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md);
  unknown arguments raise `hypergraphs_bad_input`. Ignored by the other
  methods documented on this page.

- motif:

  Which motif's null distribution to draw: `"Y"` (default), `"T"` or
  `"O"`.

## Value

A tidy data frame. The test table contains one row per motif with the
following columns:

- `motif`:

  Motif type.

- `count`:

  Observed motif count.

- `expected`:

  Mean motif count under the null model.

- `null_sd`:

  Standard deviation of the null model counts.

- `z`:

  Standardized difference between the observed and expected counts.

- `p_value`:

  Empirical permutation p-value.

- `delta`:

  Relative motif abundance.

- `normalized_delta`:

  Normalized relative abundance, as used in the HypergraphX motif
  profile.

- `n_null`:

  Number of null model draws.

- `method`:

  Test method.

For temporal input, an additional leading column, `time`, gives the
snapshot time as a date for a calendar hypergraph or as a numeric time
value otherwise.

For
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md),
a base data frame containing either the test table (`what = "test"`) or
all null model counts (`what = "draws"`), with columns `run`, `motif`
and `count` in the latter case.

For [`print()`](https://rdrr.io/r/base/print.html), `x`, invisibly.

For `plot`, a ggplot object: the null distribution of the motif count as
a histogram with the observed count as a vertical line and the z-score
annotated (the paper's Figure 7).

## Details

Identical hyperedges are collapsed before counting motifs, consistent
with HypergraphX 1.5. The configuration null model repeatedly reshuffles
pairs of equal-sized hyperedges, preserving all node degrees and
hyperedge sizes before duplicate hyperedges are collapsed.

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
