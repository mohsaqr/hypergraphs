# Detect anomalous node co-occurrences in a hypergraph

The hypergraph method of
[`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) tests
whether pairs of nodes co-occur more or less often than expected under a
hypergeometric null model. The model preserves each node's co-occurrence
strength while otherwise pairing nodes at random. Pairs that co-occur
more often than expected are over-represented; those that co-occur less
often, including pairs that never co-occur, are under-represented.

## Usage

``` r
# S3 method for class 'net_hg'
hypa(x, min_count = 5L, alpha = 0.05, p_adjust = "none", top = NULL, ...)
```

## Arguments

- x:

  A `net_hg` object or a snapshot of a temporal hypergraph.

- min_count:

  A single whole number greater than or equal to 1. Defaults to `5L`. A
  pair is eligible for over-representation only if its observed count is
  at least `min_count`, and for under-representation only if its
  expected count is at least `min_count`. Pairs that meet neither
  condition are not scored.

- alpha:

  A single number strictly between 0 and 0.5. Defaults to `0.05`. The
  significance threshold applied to the adjusted p-values when assigning
  the `anomaly` classification.

- p_adjust:

  A multiple-testing adjustment method supported by
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Defaults
  to `"none"` (no adjustment). Adjustments are applied separately for
  under-representation and over-representation. See Details for the
  limitations of adjusting strict upper-tail probabilities.

- top:

  Optional number of rows to retain, starting with the most
  significantly over-represented pairs. Defaults to `NULL`, which
  retains all scored pairs.

- ...:

  Must be empty. Arguments specific to the sequence method, such as
  `order` and `action`, raise an error of class `hypergraphs_bad_input`.

## Value

A base `data.frame` with one row per scored pair, ordered by increasing
`p_adjusted_over`, with ties broken by `ratio` and then by node name.
The columns are:

- `from`, `to`: Node identifiers for the pair, in the node order of the
  hypergraph.

- `observed`: Observed co-occurrence count, or `0` for a pair that never
  co-occurs.

- `expected`: Expected co-occurrence count, \\E\_{ij}\\, under the
  fitted null model.

- `ratio`: Ratio of the observed count to the expected count.

- `p_under`, `p_over`: Unadjusted lower-tail and strict upper-tail
  probabilities, respectively.

- `p_adjusted_under`, `p_adjusted_over`: Lower-tail and upper-tail
  probabilities after the specified multiple-testing adjustment.

- `anomaly`: Classification of the pair as `"over"`, `"under"`, or
  `"normal"`.

The `"hypa_fit"` attribute contains information about the fitted null
model: `converged` (whether the fit converged), `iterations` (the number
of iterations), `max_error` (the largest absolute strength error), and
`n_cooccurrences` (the total co-occurrence count, \\m\\).

An error of class `hypergraphs_bad_input` is raised if an argument is
invalid. An error of class `hypergraphs_empty_result` is raised if no
pairs co-occur or if no pair meets either `min_count` threshold. A
warning of class `hypergraphs_no_converge` is raised if the null model
cannot be fitted to its tolerance.

## Details

This is the undirected counterpart of
[`hypa.default()`](https://pak.dynasite.org/hypergraphs/reference/hypa.default.md),
which applies the same null model to paths in a higher-order network.
Both methods return the same set of columns.

The test is analytical and requires no resampling. Unlike
[`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md),
which uses Monte Carlo simulations to test for excess repetition across
the hypergraph as a whole and returns a single row, this method tests
individual node pairs and returns one row per scored pair.

**Observed counts.** For a pair of nodes \\i \< j\\, the observed count
\\c\_{ij}\\ is the number of hyperedges containing both nodes. Hyperedge
weights are ignored, and repeated hyperedges are counted separately. The
total co-occurrence count is \\m = \sum\_{i\<j} c\_{ij}\\, and the
strength of node \\i\\ is \\s_i = \sum\_{j \ne i} c\_{ij}\\, giving
\\\sum_i s_i = 2m\\.

**Null model.** All unordered pairs of distinct nodes with positive
strength are included in the null model, whether or not they co-occur in
the observed hypergraph. The expected count for a pair is \\E\_{ij} =
x_i x_j\\, where the fitness parameters \\x\\ are fitted so that
\\\sum\_{j \ne i} E\_{ij} = s_i\\ for every node. The model therefore
preserves the observed strength of each node, analogous to preserving
the in-strengths and out-strengths of a De Bruijn graph in the sequence
method.

The fitness parameters are estimated using the damped fixed-point
iteration \\x_i \leftarrow \sqrt{x_i s_i / (X - x_i)}\\, where \\X =
\sum_k x_k\\. Iteration stops when the largest absolute strength error
falls below \\10^{-10} m\\ or after 10,000 sweeps. Each sweep has
complexity \\O(n)\\ and does not require an \\n \times n\\ matrix.

For three or more nodes with positive strength, a solution with positive
fitness parameters exists if and only if no single node belongs to every
co-occurring pair. For a star-like hypergraph in which one node belongs
to every such pair, the fit cannot converge. The result is returned with
a warning of class `hypergraphs_no_converge`.

**Test.** The propensity of a pair is \\\Xi\_{ij} = m E\_{ij}\\, and the
propensities sum to \\m^2\\. The observed count \\f = c\_{ij}\\ is
evaluated under a hypergeometric distribution with population size \\N =
m^2\\, \\K = \mathrm{round}(\Xi\_{ij})\\ successes in the population,
and \\n = m\\ draws. The distribution has mean \\E\_{ij}\\, up to
rounding.

The lower-tail probability, `p_under`, is \\P(X \le f)\\. The strict
upper-tail probability, `p_over`, is \\P(X \> f)\\, or `1 - p_under`.
Without multiplicity correction, the criterion for over-representation
is equivalent to requiring the HYPA score \\P(X \le f)\\ to exceed \\1 -
\alpha\\. For small counts, the strict upper-tail test rejects more
often than \\\alpha\\ under the null model. The `min_count` argument
limits this problem.

**Pair selection and classification.** A pair is scored if either its
observed count or its expected count is at least `min_count`. The
observed count determines eligibility for over-representation; the
expected count determines eligibility for under-representation. Pairs
that never co-occur can therefore be scored. Because the expected counts
sum to \\m\\, at most `m / min_count` pairs meet the expected-count
threshold.

Each scored pair is classified as follows:

- `"under"` if `expected >= min_count` and `p_adjusted_under < alpha`.

- `"over"` otherwise, if `observed >= min_count` and
  `p_adjusted_over < alpha`.

- `"normal"` otherwise.

Pair selection is based on counts, not p-values. The null model is
fitted independently of `min_count`, using all possible pairs.
Increasing `min_count` changes which pairs are tested but does not
change their expected counts.

**Multiple testing.** By default, `p_adjust = "none"` compares the
unadjusted tail probabilities directly with `alpha`. Any method
supported by
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) can be used
instead.

Adjustments are applied separately to the under-representation and
over-representation probabilities. Each family of hypotheses includes
all \\n(n-1)/2\\ possible pairs among the \\n\\ nodes with positive
strength, just as the sequence method includes all possible paths. Only
the scored pairs are computed explicitly; the remaining pairs are
accounted for through the `n` argument of
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), which
treats their p-values as larger than those supplied.

Adjusting only for the scored pairs would provide insufficient
correction because selection depends partly on the observed counts. The
strict upper-tail probabilities are not conservative p-values, so using
`p_adjust = "BH"` does not guarantee control of the false discovery
rate.

**Temporal hypergraphs.** To examine anomalies over time, score
successive cumulative snapshots obtained with
`hg_snapshot(hg, at = ..., mode = "cumulative")`. Unlike disjoint time
intervals, which divide the evidence for each pair across intervals and
increase the number of tests, cumulative snapshots accumulate evidence
and show when a pair becomes anomalous.

## See also

[`hypa.default()`](https://pak.dynasite.org/hypergraphs/reference/hypa.default.md)
for anomaly detection in sequence paths using the same null model, and
[`hg_null_test()`](https://pak.dynasite.org/hypergraphs/reference/hg_null_test.md)
for Monte Carlo tests of the hypergraph as a whole.

## Examples

``` r
memberships <- data.frame(
  actor = c("a","b","c", "a","b","d", "a","b","e", "c","d","e", "a","b","f"),
  group = rep(c("g1","g2","g3","g4","g5"), each = 3)
)
hg <- hypergraph_membership(memberships, node = "actor", hyperedge = "group")
hypa(hg, min_count = 2L)
#>   from to observed expected    ratio   p_under    p_over p_adjusted_under
#> 1    a  b        4 3.354836 1.192309 0.7801609 0.2198391        0.7801609
#>   p_adjusted_over anomaly
#> 1       0.2198391  normal
```
