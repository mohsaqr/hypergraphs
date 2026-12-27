# Permutation tests for differences between two groups

Compare node centralities between groups of hyperedges or transition
probabilities between groups of sequences. Group differences are tested
using permutations of group labels. Hypergraph comparisons also provide
bootstrap confidence intervals.

## Usage

``` r
hg_compare(x, ...)

# Default S3 method
hg_compare(x, ...)
```

## Arguments

- x:

  A grouped memory network fitted with
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) using
  the `group` argument, or a hypergraph of class `net_hg`.

- ...:

  Additional arguments passed to the comparison method. The available
  arguments depend on the class of `x`.

  **Arguments for both methods**

  `groups`

  :   Two group names specifying the direction of the comparison (first
      group minus second group). May be omitted if there are exactly two
      groups.

  `n_perm`

  :   Number of permutations of group labels. Must be at least 2.
      Defaults to `1000`.

  `alpha`

  :   Significance threshold applied to Benjamini-Hochberg adjusted
      p-values to determine the `significant` flag. Defaults to `0.05`.

  `seed`

  :   An integer seed for reproducible resampling. Defaults to `NULL`.

  **Hypergraph arguments**
  ([`hg_compare.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.net_hg.md))

  `group`

  :   Name of the hyperedge attribute containing group labels. Required.
      Available attributes can be inspected with
      `hg_get(x, what = "edge_data")`.

  `cluster`

  :   Name of the attribute identifying independent clusters, such as
      students. Use `NULL` when units are independent.

  `unit`

  :   Name of the attribute identifying units that share a single group
      label, such as prompts containing multiple messages. Each unit
      must belong to a single cluster. Use `NULL` to treat each
      hyperedge as a separate unit.

  `type`

  :   One or more centrality measures: `"degree"`, `"clique"` and
      `"pagerank"`. By default, all three are compared.

  `n_boot`

  :   Number of bootstrap draws. Must be at least 2. Defaults to `1000`.

  `level`

  :   Confidence level for bootstrap confidence intervals. Defaults to
      `0.95`.

  `damping`

  :   Probability of following a link in PageRank. Defaults to `0.85`.

  **Grouped memory network arguments**
  ([`hg_compare.hypergraphs_memory_group()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.hypergraphs_memory_group.md))

  `parallel`

  :   Logical. If `TRUE`, permutations are evaluated in parallel.
      Defaults to `FALSE`. On Windows, permutations are always evaluated
      serially.

  `n_cores`

  :   Number of workers used for parallel evaluation. Defaults to `2`.

## Value

An object of class `hypergraphs_comparison` for a grouped memory
network, or `hypergraphs_hg_comparison` for a hypergraph. Use
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md)
to extract the comparison results. Unsupported inputs raise a
`hypergraphs_bad_input` error.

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
fit <- hg_compare(messages, group = "level", groups = c("high", "low"),
                  cluster = "student", n_perm = 99, n_boot = 99, seed = 1)
hg_get(fit, measure = "degree")
#>    node measure high   low   diff  lower  upper p_value p_adj significant
#> 1   ask  degree  1.0 0.375  0.625  0.500  0.875    0.01  0.03        TRUE
#> 2 check  degree  0.5 0.625 -0.125 -0.375  0.000    1.00  1.00       FALSE
#> 3  plan  degree  0.5 1.000 -0.500 -0.500 -0.500    0.10  0.15       FALSE
#>   higher
#> 1   high
#> 2    low
#> 3    low

paths <- c(rep(list(c("a", "b", "c", "a")), 4),
           rep(list(c("a", "b", "d", "a")), 4))
net <- hon(paths, group = rep(c("A", "B"), each = 4), max_order = 2)
hg_get(hg_compare(net, n_perm = 19, seed = 1), what = "global")
#>   statistic p_value n_comparable n_rules n_perm_used
#> 1       0.5     0.1            3       5          19
```
