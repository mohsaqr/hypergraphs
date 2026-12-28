# Extract tables from hypergraphs objects

Extract tables from objects returned by the hypergraphs package,
including hypergraphs, memory networks, simplicial complexes, inference
results and community detection results.

## Usage

``` r
hg_get(x, what = NULL, ...)

# Default S3 method
hg_get(x, what = NULL, ...)

# S3 method for class 'net_hg_pairwise'
hg_get(x, what = c("edges", "nodes"), ..., sort_by = NULL, top = NULL)
```

## Arguments

- x:

  An object returned by the hypergraphs package.

- what:

  Name of the table to return. The default, `NULL`, selects the primary
  table of `x`. See *Tables by class* for the available tables. For a
  pairwise network, use `"edges"` (default) or `"nodes"`.

- ...:

  Additional named arguments for filtering and sorting the selected
  table. Omit optional filters to retain all rows. See *Tables by class*
  for the available tables.

  **Text and classification**

  `node`

  :   Document IDs, or a table containing a `node` column, used to
      filter `"documents"` or classification `"predictions"`.

  `split`

  :   Select predictions for `"train"`, `"test"` or `"unlabeled"`
      documents.

  `correct`

  :   Select correct (`TRUE`) or incorrect (`FALSE`) test predictions.

  `sort_by`

  :   Sort predictions by `"score"` or `"margin"`, or vocabulary by
      `"count"` or `"doc_freq"`, in decreasing order.

  **Topic models from
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)**

  `n`

  :   Number of words to return per topic in the `"words"` table. The
      default is `10`.

  `topic`

  :   Topic labels, such as `"Topic 3"`, used to filter `"shares"`,
      `"words"` or `"prevalence"`.

  `group`

  :   Document groups used to calculate `"prevalence"`. Specify groups
      as the name of a document column, a vector named by document ID,
      or a table containing `node` and one of `label`, `cluster`,
      `community` or `predicted`.

  **Community fits from
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)**

  `converged`

  :   Filter the IRMM `"runs"` table to retain runs that converged
      (`TRUE`) or reached the iteration limit (`FALSE`).

  `sort_by`

  :   Sort `"runs"` by `"n_communities"` or, for IRMM results, by
      `"modularity"` or `"iterations"`.

  `community`

  :   Integer community IDs used to filter the `"states"`, `"physical"`
      or `"modules"` tables of memory community results.

  `overlapping`

  :   For `"physical"`, use `TRUE` to retain only states belonging to
      more than one community. The default is `FALSE`.

  **Rules, bootstrap samples and comparisons**

  `order_min`

  :   Minimum context order for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      rules or
      [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
      edges. Use `2` to exclude first-order rules.

  `min_support`

  :   Minimum bootstrap support, between 0 and 1.

  `measure`

  :   One or more computed centrality measures to retain in a hypergraph
      comparison.

  `significant`

  :   Use `TRUE` to retain only rows with adjusted p-values below the
      significance threshold in the node or edge tables returned by
      [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md).
      The default is `FALSE`.

  `sort_by`

  :   Sort rules or bootstrap edges by `"count"` or `"probability"`, or
      bootstrap edges by `"support"`. For comparisons, use `"p_adj"`
      (increasing order), `"abs_diff"` (decreasing order) or `"count"`
      (rule edges only).

  **Paths and transitions**

  `order`

  :   Context order for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      pathways, or model layer for
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      transitions or pathways. The default includes all context orders
      for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      and selects the fitted order for
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md).

  `k`

  :   Path length, measured in states, for the
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      `"paths"` table. Must be between 2 and the highest model order
      plus 1. The default is `2`.

  `min_count`

  :   Minimum count for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      pathways,
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      transitions or pathways, or
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
      contexts. The default is `1` for pathways and transitions; no
      count filter is applied by default to memory contexts.

  `min_prob`

  :   Minimum probability for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      or
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      pathways. The default is `0`.

  `flips`

  :   For
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
      results, select contexts in which the most likely next state
      differs from (`TRUE`) or agrees with (`FALSE`) the first-order
      prediction. The default sorting option is `sort_by = "kl"`.

  `type`

  :   Select
      [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
      anomalies or pathways using `"all"`, `"over"` or `"under"`. The
      default is inherited from the fitted object.

  `order_by`

  :   Sort HYPA tables other than `"pathways"` by `"sig"`, `"ratio"`,
      `"freq"` or `"path"`. The default is inherited from the fitted
      object. See
      [`hg_get.net_hypa()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hypa.md).

  **Markov stability from
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)**

  `from`

  :   Starting states to retain in `"passage_time"`. By default, all
      starting states are included.

  `to`

  :   Destination states to retain in `"passage_time"`. By default, all
      destination states are included.

  `decreasing`

  :   Logical. When `sort_by` specifies a column, sort in decreasing
      (`TRUE`, the default) or increasing (`FALSE`) order.

  **Simplicial complexes and persistence**

  `dimension`

  :   Dimension to retain when extracting simplices, validation sets or
      persistent homology. Dimension 0 corresponds to vertices in a
      simplicial complex or connected components in homology.

  `normalized`

  :   Logical. For the simplicial `"degree"` table, divide each count by
      its maximum possible value (`TRUE`) or return the original counts
      (`FALSE`, the default).

  `sort_by`

  :   Use `"persistence"` to sort the persistence table from the
      longest-lived to the shortest-lived features.

  `k`

  :   Positive integer specifying the level of a persistence landscape
      to return. By default, all levels are returned.

- sort_by:

  Name of a supported column by which to sort the selected table. For
  hypergraphs, use `"size"` or `"weight"` for edges, `"degree"` for
  nodes, or `"weight"` for memberships. For pairwise networks, use
  `"weight"` for edges or `"degree"` or `"strength"` for nodes. These
  options sort rows in decreasing order. The default, `NULL`, preserves
  the original row order.

- top:

  Positive integer specifying the maximum number of rows to return after
  filtering and sorting. The default, `NULL`, returns all rows. For
  grouped
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) and
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  results, the limit applies separately to each group. This argument is
  not supported for snapshots, motif tests, memory communities or
  comparisons of community fits.

## Value

A base `data.frame` with one row per observation in the selected table.
If no method is available for the class of `x`, an error of class
`hypergraphs_bad_input` is raised, identifying the unsupported class.

## Details

Use `what` to select a table. By default, `hg_get()` returns the primary
table of the object. Available filters and sorting options depend on the
class of `x` and the selected table.

## Tables by class

Where multiple tables are available, the first is returned by default.

- `net_hg` (hypergraphs):

  `"edges"`, `"nodes"`, `"memberships"`, `"sets"`, `"state_counts"`,
  `"edge_data"`; see
  [`hg_get.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hg.md).

- `text_hypergraph`:

  `"weights"`, `"documents"`, `"vocabulary"`, `"sentences"`; see
  [`hg_get.text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.text_hypergraph.md).

- `net_hg_backbone`
  ([`hg_backbone()`](https://pak.dynasite.org/hypergraphs/reference/hg_backbone.md)):

  The tables of the hypergraph it is, and `"roles"` and `"summary"`.

- `net_temporal_hypergraph`:

  `"memberships"`, `"edges"`, `"nodes"`.

- `net_hg_snapshots`
  ([`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md)):

  A table containing one row of size statistics per snapshot. Leave
  `what = NULL`.

- `net_hg_pairwise`
  ([`pairwise_network()`](https://pak.dynasite.org/hypergraphs/reference/pairwise_network.md)):

  `"edges"`, `"nodes"`.

- `net_hg_topics`
  ([`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)):

  `"topics"`, `"shares"`, `"words"`, `"documents"`, `"restarts"`,
  `"prevalence"`.

- `net_hg_mmsbm`
  ([`hg_mmsbm()`](https://pak.dynasite.org/hypergraphs/reference/hg_mmsbm.md)):

  `"membership"`, `"nodes"`, `"affinity"`, `"restarts"`.

- `hg_classification`
  ([`hg_classify()`](https://pak.dynasite.org/hypergraphs/reference/hg_classify.md)
  with `holdout`):

  `"predictions"`, `"accuracy"`, `"classes"`, `"confusion"`.

- `hg_communities`
  ([`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  applied to a hypergraph):

  `"medoid"`, `"partitions"`, `"runs"`, `"sizes"`, `"ami"`, `"ari"`,
  `"nmi"`, `"weights"`; see
  [`hg_get.hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.hg_communities.md).

- `hypergraphs_community_comparison`
  ([`hg_compare_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare_communities.md)):

  `"summary"`, `"similarity"`, `"sizes"`, `"quality"`.

- `hypergraphs_motifs`
  ([`hg_motifs()`](https://pak.dynasite.org/hypergraphs/reference/hg_motifs.md)):

  `"test"`, `"draws"`.

- `net_hon`
  ([`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)):

  `"rules"`, `"nodes"`, `"pathways"`.

- `net_honem`
  ([`honem()`](https://pak.dynasite.org/hypergraphs/reference/honem.md)):

  `"embeddings"`, `"variance"`.

- `net_hypa`
  ([`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
  applied to sequences):

  `"anomalies"`, `"scores"`, `"over"`, `"under"`, `"pathways"`.

- `net_mogen`
  ([`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)):

  `"orders"`, `"transitions"`, `"paths"`, `"pathways"`.

- `net_markov_order` and `net_markov_order_group`
  ([`markov_order()`](https://pak.dynasite.org/hypergraphs/reference/markov_order.md)):

  `"orders"`, `"null"`.

- `net_path_dependence`
  ([`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)):

  `"contexts"`.

- `net_markov_stability` and `net_markov_stability_group`
  ([`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)):

  `"states"`, `"passage_time"`, `"stationary"`.

- `hypergraphs_bootstrap`
  ([`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)):

  `"edges"`.

- `hypergraphs_hg_comparison`
  ([`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
  applied to a hypergraph):

  `"nodes"`, with one row per node and measure.

- `hypergraphs_memory_group` and `hypergraphs_bootstrap_group`:

  Tables from
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) and
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md),
  respectively, combined across groups.

- `hypergraphs_comparison`
  ([`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)):

  `"edges"`, `"global"`.

- `hypergraphs_memory_communities`
  ([`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  applied to a memory network):

  `"states"`, `"physical"`, `"modules"`, `"trials"`, `"first_order"`,
  `"codelength"`.

- `hypergraphs_summary`
  ([`summary()`](https://rdrr.io/r/base/summary.html) of a result):

  One table for each part of the summary, using the names shown in the
  printed summary.

- `simplicial_complex`
  ([`simplicial()`](https://pak.dynasite.org/hypergraphs/reference/simplicial.md)):

  `"simplices"`, `"f_vector"`, `"betti"`, `"degree"`, `"validation"`.

- `q_analysis`
  ([`hg_qanalysis()`](https://pak.dynasite.org/hypergraphs/reference/hg_qanalysis.md)):

  `"q_levels"`, `"nodes"`.

- `persistent_homology`
  ([`hg_homology()`](https://pak.dynasite.org/hypergraphs/reference/hg_homology.md)):

  `"persistence"`, `"betti"`.

- `persistence_landscape`
  ([`hg_landscape()`](https://pak.dynasite.org/hypergraphs/reference/hg_landscape.md)):

  `"landscape"`.

## Examples

``` r
hg <- hypergraph_window(list(s1 = c("a", "b", "a", "c")), window = 2L)
hg_get(hg)
#>   hyperedge size members weight
#> 1        h1    2    a, b      2
#> 2        h2    2    a, c      1
hg_get(hg, what = "nodes", sort_by = "degree", top = 2)
#>   node degree
#> 1    a      2
#> 2    b      1

seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"),
             c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
net <- hon(seqs, max_order = 2)
hg_get(net, what = "rules", sort_by = "count", top = 2)
#>          path   from to count probability from_order to_order
#> 1      a -> b      a  b     4           1          1        2
#> 2 a -> b -> c a -> b  c     4           1          2        1
hg_get(net, what = "pathways", min_count = 1, min_prob = 0.1)
#>    pathway
#> 1 a b -> c
#> 2 x b -> d
hg_get(mogen(seqs, max_order = 2), what = "paths", k = 2)
#>   k   path count proportion
#> 1 2 a -> b     4        0.2
#> 2 2 b -> c     4        0.2
#> 3 2 b -> d     4        0.2
#> 4 2 x -> b     4        0.2
#> 5 2 c -> a     2        0.1
#> 6 2 d -> x     2        0.1

# two groups of sequences: random steps against a fixed cycle
set.seed(1)
random <- replicate(6, sample(c("a", "b", "c"), 12, replace = TRUE),
                    simplify = FALSE)
cycle <- replicate(6, rep(c("a", "b", "c", "b"), 3), simplify = FALSE)
groups <- hon(c(random, cycle), group = rep(c("random", "cycle"), each = 6),
              max_order = 2)
test <- hg_compare(groups, n_perm = 99, seed = 1)
hg_get(test, significant = TRUE, sort_by = "p_adj", top = 3)
#>   from to order count count_cycle count_random probability_cycle
#> 1    a  a     1     7           0            7                 0
#> 2    a  b     1    23          18            5                 1
#> 3    a  c     1     8           0            8                 0
#>   probability_random  diff p_value      p_adj significant n_perm_used
#> 1               0.35 -0.35    0.01 0.01333333        TRUE          99
#> 2               0.25  0.75    0.01 0.01333333        TRUE          99
#> 3               0.40 -0.40    0.01 0.01333333        TRUE          99
```
