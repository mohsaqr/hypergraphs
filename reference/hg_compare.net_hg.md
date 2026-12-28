# Compare node centralities between two groups of hyperedges

Tests whether the centrality of each node differs between two groups of
hyperedges, such as messages from high and low performers. The
hyperedges in each group form a separate hypergraph in which node
centralities are computed. The test statistic is the difference in
centrality between the first and second groups. Permutation tests
provide p-values, and bootstrapping provides confidence intervals.

## Usage

``` r
# S3 method for class 'net_hg'
hg_compare(
  x,
  group,
  groups = NULL,
  cluster = NULL,
  unit = NULL,
  type = c("degree", "clique", "pagerank"),
  n_perm = 1000L,
  n_boot = 1000L,
  level = 0.95,
  alpha = 0.05,
  damping = 0.85,
  seed = NULL,
  ...
)
```

## Arguments

- x:

  A hypergraph (`net_hg`) with the hyperedge attributes specified by
  `group`, `cluster` and `unit`. Such attributes can be supplied to
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  through additional columns of a membership table, provided that their
  values are constant within each hyperedge. They can be retrieved using
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  with `what = "edge_data"`.

- group:

  Character string specifying the hyperedge attribute that defines the
  groups.

- groups:

  Character vector of length two specifying the groups to compare.
  Differences are calculated as the first group minus the second. May be
  omitted if `group` has exactly two distinct values.

- cluster:

  Character string specifying the hyperedge attribute that identifies
  independent clusters, such as students. The default, `NULL`, specifies
  no clustering.

- unit:

  Character string specifying the hyperedge attribute that identifies
  units sharing a group label, such as prompts containing several
  messages. If `NULL` (the default), each hyperedge is treated as a
  separate unit. Group labels must be constant within each unit, and
  each unit must belong to a single cluster.

- type:

  Character vector specifying the centrality measures to compare. Any
  combination of `"degree"`, `"clique"` and `"pagerank"`. Defaults to
  all three measures.

- n_perm, n_boot:

  Number of label permutations and bootstrap samples, respectively. Both
  must be integers greater than or equal to two. Default to `1000` each.

- level:

  Confidence level for the bootstrap intervals. Defaults to `0.95`.

- alpha:

  Significance level applied to the adjusted p-values to determine the
  `significant` flag. Defaults to `0.05`.

- damping:

  PageRank damping factor, as in
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md).
  At most `0.9998` when PageRank is compared: closer to 1 its scores are
  not computed precisely enough to tell two groups apart. Defaults to
  `0.85`.

- seed:

  `NULL` or a single integer-valued number. The caller's random number
  generator state is restored on exit.

- ...:

  Must be empty. Supplying an argument supported only by the
  memory-network method raises `hypergraphs_bad_input`.

## Value

An object of class `hypergraphs_hg_comparison`, with `print`, `summary`
and `plot` methods. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to retrieve the results as a table with one row per node and centrality
measure and the following columns:

- `node`: node identifier.

- `measure`: centrality measure.

- Two columns named after the groups, containing the node's centrality
  in each group.

- `diff`: centrality in the first group minus centrality in the second
  group. A difference within the precision of the two scores is `0`:
  their rounding error, and for PageRank also the error that its
  iteration leaves (about `1e-11` at the default damping).

- `lower`, `upper`: lower and upper bootstrap confidence limits.

- `p_value`: permutation p-value.

- `p_adj`: Benjamini-Hochberg-adjusted p-value.

- `significant`: whether the adjusted p-value is below `alpha`.

- `higher`: the name of the group with the higher centrality, or
  `"equal"` if `diff` is `0`.

An error of class `hypergraphs_bad_input` is raised if a specified
attribute is missing, `groups` does not identify two groups defined by
`group`, group labels vary within a unit, or a unit spans multiple
clusters. Hyperedges with missing group labels are excluded with the
warning `hypergraphs_dropped_rows`.

## Details

**Measures.** Three centrality measures are available:

- `"degree"`: the proportion of hyperedges in a group that contain the
  node.

- `"clique"`: clique-motif eigenvector centrality, scaled to unit
  length.

- `"pagerank"`: EDVW hypergraph PageRank, scaled to sum to one.

The clique and PageRank centralities are those of
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md).
PageRank is iterated further here, to a tolerance of `1e-12`, so that
two scores can be compared; its values agree with
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
to about seven decimal places.

All three measures are normalized within each group so that differences
in centrality do not simply reflect differences in the number of
hyperedges. The unnormalized measures available in
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
are therefore not supported. A node that does not occur in any hyperedge
of a group receives a centrality value of zero in that group.

**Permutation tests.** The permutation procedure accounts for nested
data structures, such as messages nested within prompts and prompts
nested within students. The `unit` argument identifies the units to
which group labels are assigned, and `cluster` identifies independent
clusters.

The permutation scheme depends on the grouping structure:

- If group labels vary within clusters, unit labels are permuted within
  each cluster, preserving its group composition. Clusters containing
  units from only one group contribute no permutation variation.

- If group labels are constant within every cluster, group labels are
  permuted among clusters.

- If `cluster` is `NULL`, group labels are permuted freely among units.

The permutation p-value is calculated as `(1 + extreme) / (n_perm + 1)`,
where `extreme` is the number of permuted statistics at least as extreme
as the observed statistic. P-values for all nodes and measures are
adjusted jointly using the Benjamini-Hochberg method. This procedure
extends permutation-based comparisons of network centralities to
hypergraphs.

**Confidence intervals.** Percentile confidence intervals are obtained
by resampling clusters with replacement, or units if `cluster` is
`NULL`. Each sampled cluster or unit retains all of its hyperedges.
Bootstrap samples in which either group contains no hyperedges are
omitted. The warning `hypergraphs_undefined_statistic` reports the
number of omitted samples, and `n_boot_used` records the number of
retained samples.

## See also

[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = c("plan", "ask", "plan", "check", "ask", "check", "plan", "ask",
           "ask", "check", "plan", "check", "plan", "ask", "plan", "check",
           "plan", "ask", "plan", "ask", "ask", "check", "plan", "check",
           "ask", "check", "plan", "ask", "plan", "ask", "plan", "check"),
  student = rep(paste0("s", 1:4), each = 8),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
comparison <- hg_compare(messages, group = "level", cluster = "student",
                         n_perm = 99, n_boot = 99, seed = 1)
comparison
#> Hypergraph comparison of `level`: high (8 hyperedges) vs low (8 hyperedges)
#>   99 permutations of units within clusters; 99 of 99 bootstrap draws
#>     (95% intervals)
#>   Significant (BH, alpha = 0.05): 4 of 9 node-measure pairs
#>   node  measure      high       low        diff      lower      upper p_value
#>    ask   degree 1.0000000 0.3750000  0.62500000  0.5000000  0.8750000    0.01
#>  check   degree 0.5000000 0.6250000 -0.12500000 -0.3750000  0.0000000    1.00
#>   plan   degree 0.5000000 1.0000000 -0.50000000 -0.5000000 -0.5000000    0.10
#>    ask   clique 0.7071068 0.3638034  0.34330334  0.2071068  0.6071068    0.01
#>  check   clique 0.5000000 0.6063391 -0.10633906 -0.2000000  0.0000000    0.36
#>   plan   clique 0.5000000 0.7071068 -0.20710678 -0.2071068 -0.2071068    0.10
#>    ask pagerank 0.4750000 0.2186141  0.25638587  0.2125000  0.3441576    0.01
#>  check pagerank 0.2625000 0.3063859 -0.04388587 -0.1316576  0.0000000    1.00
#>   plan pagerank 0.2625000 0.4750000 -0.21250000 -0.2125000 -0.2125000    0.02
#>      p_adj significant higher
#>  0.0300000        TRUE   high
#>  1.0000000       FALSE    low
#>  0.1500000       FALSE    low
#>  0.0300000        TRUE   high
#>  0.4628571       FALSE    low
#>  0.1500000       FALSE    low
#>  0.0300000        TRUE   high
#>  1.0000000       FALSE    low
#>  0.0450000        TRUE    low
hg_get(comparison, measure = "degree")
#>    node measure high   low   diff  lower  upper p_value p_adj significant
#> 1   ask  degree  1.0 0.375  0.625  0.500  0.875    0.01  0.03        TRUE
#> 2 check  degree  0.5 0.625 -0.125 -0.375  0.000    1.00  1.00       FALSE
#> 3  plan  degree  0.5 1.000 -0.500 -0.500 -0.500    0.10  0.15       FALSE
#>   higher
#> 1   high
#> 2    low
#> 3    low
```
