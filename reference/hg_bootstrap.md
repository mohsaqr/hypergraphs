# Bootstrap inference for higher-order network rules

Perform a nonparametric bootstrap of the rules in a higher-order network
(see [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md))
by resampling sequences with replacement. For each rule edge in the
observed network, the bootstrap provides a percentile confidence
interval for its conditional probability and a measure of rule support.

## Usage

``` r
hg_bootstrap(
  data,
  n_boot = 500L,
  level = 0.95,
  max_order = 5L,
  min_freq = 1L,
  collapse_repeats = FALSE,
  action = NULL,
  actor = NULL,
  time = NULL,
  parallel = FALSE,
  n_cores = 2L,
  seed = NULL,
  session = NULL,
  time_threshold = 900,
  timezone = "UTC"
)
```

## Arguments

- data:

  Sequence data in any of the forms described in
  [sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md):
  a long-format event table (with `action`), a wide-format data frame
  with one sequence per row, a list of vectors, or a model object
  containing its sequences. If `data` is a grouped model fitted by
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) using
  `group`, each group is resampled separately using its own model
  settings. The result is a `hypergraphs_bootstrap_group` object
  containing one bootstrap result per group. Its
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  methods combine the results into a single table with a `group` column.
  The estimation and long-format input settings are inherited from the
  grouped model; supplying any of these arguments raises a
  `hypergraphs_bad_input` error.

- n_boot:

  Integer greater than or equal to two. Number of bootstrap replicates.
  Defaults to `500`.

- level:

  Numeric value strictly between zero and one. Confidence level for the
  percentile confidence intervals. Defaults to `0.95`.

- max_order:

  Integer. Maximum order considered. Defaults to `5`.

- min_freq:

  Integer. Minimum transition frequency. Transitions observed fewer than
  this many times are treated as having zero frequency. Defaults to `1`.

- collapse_repeats:

  Logical. Whether to collapse consecutive occurrences of the same state
  before extracting rules. Defaults to `FALSE`.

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

- parallel:

  Logical. If `TRUE`, process bootstrap replicates using
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  (not available on Windows). Results are identical to those obtained by
  serial execution with the same random seed.

- n_cores:

  Integer. Number of cores to use when `parallel = TRUE`.

- seed:

  Optional integer random seed. The caller's random-number stream is
  restored on exit.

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

## Value

An object of class `hypergraphs_bootstrap`, with
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods. Its
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
method returns an inference table with one row per rule edge in the
observed network and columns `from`, `to`, `order`, `count`,
`probability`, `ci_lower`, `ci_upper`, `support` and `n_boot_used`. Use
`min_support` to filter rule edges by bootstrap support and `order_min`
to restrict the results to higher-order rules. For grouped models, an
object of class `hypergraphs_bootstrap_group` is returned, as described
under `data`.

## Details

Support is the proportion of bootstrap replicates in which the
corresponding context is extracted as a rule. For a higher-order
context, support close to one indicates that its elevation to a higher
order is stable under resampling rather than specific to the observed
sample. A first-order context is extracted as a rule in every replicate
in which it is observed. Its support is therefore less than one only if
some replicates contain no sequence reaching that context. These
replicates are also excluded from `n_boot_used`.

Sequences are the sampling units. When `session` is specified,
individual sessions are resampled separately, even if they belong to the
same actor. The confidence intervals then assume independence between
sessions.

Observation counts are computed once for each sequence. Each bootstrap
replicate is obtained by aggregating these counts according to the
resampling weights and extracting rules directly from the resulting
counts, without scanning the original data again. All random draws are
generated before parallel processing begins, so serial and parallel
execution give identical results for the same random seed.

## See also

[sequence-input](https://pak.dynasite.org/hypergraphs/reference/sequence-input.md)
for event tables and session boundaries.

[`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md),
[`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)

## Examples

``` r
hg_seqs <- list(
  c("a", "b", "c", "a", "b", "c"),
  c("x", "b", "d", "x", "b", "d"),
  c("a", "b", "c", "a", "b", "c"),
  c("x", "b", "d", "x", "b", "d")
)
bs <- hg_bootstrap(hg_seqs, n_boot = 50, max_order = 2, seed = 1)
bs
#> Memory-network bootstrap: 8 rule edges (2 higher-order) from 4 sequences
#>   50 replicates, 95% percentile CIs
#>   Higher-order rule support: min 0.54, median 0.58, max 0.62
#>    from to order count probability ci_lower ci_upper support n_boot_used
#>       a  b     1     4         1.0  1.00000  1.00000    0.94          47
#>       b  c     1     4         0.5  0.00000  0.94375    1.00          50
#>       b  d     1     4         0.5  0.05625  1.00000    1.00          50
#>       c  a     1     2         1.0  1.00000  1.00000    0.94          47
#>       d  x     1     2         1.0  1.00000  1.00000    0.96          48
#>       x  b     1     4         1.0  1.00000  1.00000    0.96          48
#>  a -> b  c     2     4         1.0  1.00000  1.00000    0.54          47
#>  x -> b  d     2     4         1.0  1.00000  1.00000    0.62          48
hg_get(bs, sort_by = "support", top = 6)
#>   from to order count probability ci_lower ci_upper support n_boot_used
#> 1    b  c     1     4         0.5  0.00000  0.94375    1.00          50
#> 2    b  d     1     4         0.5  0.05625  1.00000    1.00          50
#> 3    d  x     1     2         1.0  1.00000  1.00000    0.96          48
#> 4    x  b     1     4         1.0  1.00000  1.00000    0.96          48
#> 5    a  b     1     4         1.0  1.00000  1.00000    0.94          47
#> 6    c  a     1     2         1.0  1.00000  1.00000    0.94          47
```
