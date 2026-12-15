# Permutation comparison of two groups

Compare node centralities between groups of hyperedges or compare
transition probabilities between groups of sequences. Permutations test
the group differences. Hypergraph comparisons also report bootstrap
confidence intervals.

## Usage

``` r
hg_compare(x, ...)

# Default S3 method
hg_compare(x, ...)
```

## Arguments

- x:

  A group model from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  `group`, or a `net_hg`.

- ...:

  For a hypergraph, name the grouping attribute with `group`. For a
  memory network, fit
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) with
  `group` first.

  **Both inputs**

  `groups`

  :   Two group names in subtraction order (first minus second). Omit
      when there are exactly two groups.

  `n_perm`

  :   Number of label permutations, at least 2 (default `1000`).

  `alpha`

  :   Cutoff for the `significant` flag on Benjamini-Hochberg adjusted
      p-values (default `0.05`).

  `seed`

  :   Optional integer seed (default `NULL`) for reproducible
      resampling.

  **Hypergraph**
  ([`hg_compare.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.net_hg.md))

  `group`

  :   Required name of the hyperedge attribute holding group labels.
      Inspect attributes with `hg_get(x, what = "edge_data")`.

  `cluster`

  :   Attribute identifying independent clusters, such as students.
      Leave `NULL` for independent units.

  `unit`

  :   Attribute identifying units that carry a single group label, such
      as prompts containing several messages. Each unit must belong to
      one cluster. `NULL` treats each hyperedge as a unit.

  `type`

  :   One or more of `"degree"`, `"clique"` and `"pagerank"`. The
      default compares all three.

  `n_boot`

  :   Number of bootstrap draws, at least 2 (default `1000`).

  `level`

  :   Confidence level for the bootstrap intervals (default `0.95`).

  `damping`

  :   PageRank link-following probability (default `0.85`).

  **Grouped memory networks**
  ([`hg_compare.hypergraphs_memory_group()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.hypergraphs_memory_group.md))

  `parallel`

  :   Evaluate permutations in parallel when `TRUE` (default `FALSE`).
      Windows runs serially.

  `n_cores`

  :   Workers for parallel evaluation (default `2`).

## Value

A result object read with
[`hg_get()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.md):
a `hypergraphs_comparison` for a group model, a
`hypergraphs_hg_comparison` for a hypergraph. Any other input raises
`hypergraphs_bad_input`.

## Examples

``` r
moves <- data.frame(
  message = rep(paste0("m", 1:16), each = 2),
  code = rep(c("plan", "ask", "plan", "check", "ask", "check",
               "plan", "ask"), 4),
  level = rep(c("high", "high", "low", "low"), 8)
)
moves$student <- rep(paste0("s", 1:8), each = 4)
messages <- hypergraph(moves, node = "code", hyperedge = "message")
fit <- hg_compare(messages, group = "level", groups = c("high", "low"),
                  cluster = "student", n_perm = 99, n_boot = 99, seed = 1)
hg_get(fit, measure = "degree")
#>    node measure high low diff    lower   upper p_value p_adj significant higher
#> 1   ask  degree  1.0 0.5  0.5  0.18125  0.8750    0.11 0.165       FALSE   high
#> 2 check  degree  0.5 0.5  0.0 -0.75000  0.6375    1.00 1.000       FALSE  equal
#> 3  plan  degree  0.5 1.0 -0.5 -0.81875 -0.1250    0.11 0.165       FALSE    low

paths <- c(rep(list(c("a", "b", "c", "a")), 4),
           rep(list(c("a", "b", "d", "a")), 4))
net <- hon(paths, group = rep(c("A", "B"), each = 4), max_order = 2)
hg_get(hg_compare(net, n_perm = 19, seed = 1), what = "global")
#>   statistic p_value n_comparable n_rules n_perm_used
#> 1       0.5     0.1            3       5          19
```
