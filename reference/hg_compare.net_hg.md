# Compare node centralities between two groups of hyperedges

Tests whether the nodes of a hypergraph hold a different position in two
groups of its hyperedges, such as the messages of high and low
performers. The hyperedges of each group form a hypergraph of their own;
a centrality is computed for every node in each, and the statistic is
the difference, first group minus second. Its null distribution comes
from permuting the group labels, and its interval from a bootstrap.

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

  A hypergraph (`net_hg`) whose hyperedges carry the attributes named by
  `group`, `cluster` and `unit`, such as a
  [`hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hypergraph.md)
  of a membership table whose further columns are constant within each
  hyperedge (see
  [`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
  with `what = "edge_data"`).

- group:

  The hyperedge attribute that defines the groups.

- groups:

  The two groups to compare, as a character vector of length 2; the
  first is the one the differences start from. May be omitted when
  `group` takes exactly two values.

- cluster:

  `NULL` (default) or the hyperedge attribute of the independent
  clusters, such as a student.

- unit:

  `NULL` (default; each hyperedge) or the hyperedge attribute of the
  unit that carries one group label, such as a prompt holding several
  messages. The group must be constant within each unit, and each unit
  must lie in one cluster.

- type:

  Measures to compare: any of `"degree"`, `"clique"` and `"pagerank"`.
  Default all three.

- n_perm, n_boot:

  Integers \>= 2. Label permutations and bootstrap draws. Default `1000`
  each.

- level:

  Confidence level of the bootstrap intervals. Default `0.95`.

- alpha:

  Significance level for the `significant` flag on the adjusted
  p-values. Default `0.05`.

- damping:

  PageRank damping factor, as in
  [`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md).
  Default `0.85`.

- seed:

  `NULL` or one whole number. The caller's random stream is restored on
  exit.

- ...:

  Must be empty: an argument that only the memory-network method takes
  raises `hypergraphs_bad_input`.

## Value

An object of class `hypergraphs_hg_comparison` with `print`, `summary`
and `plot` methods.
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
returns its table, one row per node and measure, with `node`, `measure`,
the node's value in each group (two columns named after the groups),
`diff` (first group minus second), `lower` and `upper` (bootstrap
interval), `p_value`, `p_adj` (Benjamini-Hochberg), `significant` and
`higher` (the group with the larger value, or `"equal"`).

Raises `hypergraphs_bad_input` when an attribute is missing, `groups`
does not name two groups of `group`, the group varies within a unit or a
unit spans clusters. Hyperedges without a value of `group` are left out
with the warning `hypergraphs_dropped_rows`.

## Details

**Measures.** `"degree"` is the share of the group's hyperedges that
contain the node. `"clique"` is the clique-motif eigenvector centrality,
scaled to unit length, and `"pagerank"` the EDVW hypergraph PageRank,
summing to one, both as in
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
(Benson 2019; Chitra and Raphael 2019). All three are normalised within
a group, so a group with more hyperedges does not score higher for that
reason; the unnormalised centralities of
[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md)
are not offered for that reason. A node that occurs in no hyperedge of a
group scores 0 there.

**Nesting.** Hyperedges often nest in larger units: messages in prompts,
prompts in students. `unit` names the attribute that carries one group
label (by default the hyperedge itself) and `cluster` the attribute
whose observations are not exchangeable with one another (a student).
When the group varies within clusters, the labels of the units are
shuffled among the units of the same cluster, a restricted permutation
that keeps every cluster's composition (Good 2005, ch. 5); a cluster
whose units all share one group contributes no variation. When the group
is constant within every cluster, the clusters themselves carry the
labels and are shuffled. Without `cluster` the units are shuffled
freely. The p-value is `(1 + extreme) / (n_perm + 1)` (Phipson and Smyth
2010), and the p-values of all nodes and measures are adjusted together
by the method of Benjamini and Hochberg (1995). The scheme is the
permutation comparison of network centralities of van Borkulo et al.
(2023) applied to hypergraphs.

**Intervals.** The interval of each difference is a percentile interval
from a cluster bootstrap: clusters (or units, without `cluster`) are
drawn with replacement and keep all of their hyperedges (Davison and
Hinkley 1997, sec. 3.8). A draw that leaves one group without hyperedges
has no difference. The warning `hypergraphs_undefined_statistic` reports
how many draws were omitted. `n_boot_used` counts the retained draws.

## References

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery
rate. *Journal of the Royal Statistical Society B*, 57(1), 289-300.
[doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

Benson, A. R. (2019). Three hypergraph eigenvector centralities. *SIAM
Journal on Mathematics of Data Science* 1(2), 293-312.

Chitra, U., & Raphael, B. J. (2019). Random walks on hypergraphs with
edge-dependent vertex weights. *Proceedings of the 36th International
Conference on Machine Learning*, PMLR 97, 1172-1181.

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and their
Application*. Cambridge University Press.

Good, P. (2005). *Permutation, Parametric and Bootstrap Tests of
Hypotheses* (3rd ed.). Springer.

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero. *Statistical Applications in Genetics and Molecular Biology* 9(1),
Article 39.
[doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)

van Borkulo, C. D., van Bork, R., Boschloo, L., Kossakowski, J. J., Tio,
P., Schoevers, R. A., Borsboom, D., & Waldorp, L. J. (2023). Comparing
network structures on three aspects: A permutation test. *Psychological
Methods* 28(6), 1273-1285.
[doi:10.1037/met0000476](https://doi.org/10.1037/met0000476)

## See also

[`hg_centrality()`](https://pak.dynasite.org/hypergraphs/reference/hg_centrality.md),
[`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = rep(c("plan", "ask", "plan", "check", "ask", "check",
               "plan", "ask"), 4),
  student = rep(paste0("s", 1:4), each = 8),
  level = rep(c("high", "high", "low", "low"), 8)
)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
comparison <- hg_compare(messages, group = "level", cluster = "student",
                         n_perm = 99, n_boot = 99, seed = 1)
comparison
#> Hypergraph comparison of `level`: high (8 hyperedges) vs low (8 hyperedges)
#>   99 permutations of units within clusters; 99 of 99 bootstrap draws (95% intervals)
#>   Significant (BH, alpha = 0.05): 0 of 9 node-measure pairs
#>   node  measure      high       low          diff         lower         upper
#>    ask   degree 1.0000000 0.5000000  5.000000e-01  5.000000e-01  5.000000e-01
#>  check   degree 0.5000000 0.5000000  0.000000e+00  0.000000e+00  0.000000e+00
#>   plan   degree 0.5000000 1.0000000 -5.000000e-01 -5.000000e-01 -5.000000e-01
#>    ask   clique 0.7071068 0.5000000  2.071068e-01  2.071068e-01  2.071068e-01
#>  check   clique 0.5000000 0.5000000 -1.110223e-16 -1.110223e-16 -1.110223e-16
#>   plan   clique 0.5000000 0.7071068 -2.071068e-01 -2.071068e-01 -2.071068e-01
#>    ask pagerank 0.4750000 0.2625000  2.125000e-01  2.125000e-01  2.125000e-01
#>  check pagerank 0.2625000 0.2625000  0.000000e+00  0.000000e+00  0.000000e+00
#>   plan pagerank 0.2625000 0.4750000 -2.125000e-01 -2.125000e-01 -2.125000e-01
#>  p_value p_adj significant higher
#>     0.15 0.225       FALSE   high
#>     1.00 1.000       FALSE  equal
#>     0.12 0.225       FALSE    low
#>     0.15 0.225       FALSE   high
#>     1.00 1.000       FALSE  equal
#>     0.12 0.225       FALSE    low
#>     0.03 0.135       FALSE   high
#>     1.00 1.000       FALSE  equal
#>     0.03 0.135       FALSE    low
hg_get(comparison, measure = "degree")
#>    node measure high low diff lower upper p_value p_adj significant higher
#> 1   ask  degree  1.0 0.5  0.5   0.5   0.5    0.15 0.225       FALSE   high
#> 2 check  degree  0.5 0.5  0.0   0.0   0.0    1.00 1.000       FALSE  equal
#> 3  plan  degree  0.5 1.0 -0.5  -0.5  -0.5    0.12 0.225       FALSE    low
```
