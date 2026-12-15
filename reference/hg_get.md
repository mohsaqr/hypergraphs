# Read a table from any hypergraphs object

`hg_get()` reads the tables of every object the package returns: a
hypergraph, a memory network, a simplicial complex, an inference result
or a community result. `what` selects the table, and `what = NULL` (the
default) returns the object's primary table. Filters, orderings and
`top` are named arguments of the method for the object's class.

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

  A hypergraphs object.

- what:

  `NULL` (default) for the object's primary table, or the name of one of
  its tables (see *Tables by class*). For a pairwise network, choose
  `"edges"` (default) or `"nodes"`.

- ...:

  Name filters for the selected table. Omit optional filters to keep all
  rows. See *Tables by class* for the available tables.

  **Text and classification**

  `node`

  :   Document IDs or a table with a `node` column for `"documents"` or
      classification `"predictions"`.

  `split`

  :   Keep predictions for `"train"`, `"test"` or `"unlabelled"`
      documents.

  `correct`

  :   Keep only correct (`TRUE`) or incorrect (`FALSE`) test
      predictions.

  `sort_by`

  :   Rank predictions by `"score"` or `"margin"` and vocabulary by
      `"count"` or `"doc_freq"`, largest first.

  **Topic models from
  [`hg_topics()`](https://pak.dynasite.org/hypergraphs/reference/hg_topics.md)**

  `n`

  :   Number of words per topic in `"words"` (default `10`).

  `topic`

  :   Topic labels such as `"Topic 3"` for `"shares"`, `"words"` or
      `"prevalence"`.

  `group`

  :   For `"prevalence"`, identify groups with a document column name, a
      vector named by document ID, or a table of `node` and one of
      `label`, `cluster`, `community` or `predicted`.

  **Community fits from
  [`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)**

  `converged`

  :   Filter IRMM `"runs"` to runs that converged (`TRUE`) or reached
      the iteration limit (`FALSE`).

  `sort_by`

  :   Rank `"runs"` by `"n_communities"` or, for IRMM, `"modularity"` or
      `"iterations"`.

  `community`

  :   Integer community IDs to keep in memory `"states"`, `"physical"`
      or `"modules"` tables.

  `overlapping`

  :   With `"physical"`, set `TRUE` to keep only states in multiple
      communities (default `FALSE`).

  **Rules, bootstrap samples and comparisons**

  `order_min`

  :   Minimum context order for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      rules or
      [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
      edges. Use `2` to exclude first-order rules.

  `min_support`

  :   Minimum bootstrap support, from 0 to 1.

  `measure`

  :   One or more computed centralities for a hypergraph comparison.

  `significant`

  :   Use `TRUE` to keep only results below the adjusted p-value
      threshold in
      [`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)
      node or edge tables (default `FALSE`).

  `sort_by`

  :   Rank rules or bootstrap edges by `"count"` or `"probability"`, or
      bootstrap edges by `"support"`. For comparisons use `"p_adj"`
      (smallest first), `"abs_diff"` (largest first) or `"count"` (rule
      edges only).

  **Paths and transitions**

  `order`

  :   Select a context order for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      pathways (default all) or a
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      layer for transitions or pathways (default the fitted order).

  `k`

  :   For
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      `"paths"`, lengths in states, from 2 through the highest model
      order plus 1 (default `2`).

  `min_count`

  :   Minimum count for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      pathways,
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      transitions or pathways (default `1`), or
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md)
      contexts (default no filter).

  `min_prob`

  :   Minimum probability for
      [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md)
      or
      [`mogen()`](https://pak.dynasite.org/hypergraphs/reference/mogen.md)
      pathways (default `0`).

  `flips`

  :   With
      [`memory()`](https://pak.dynasite.org/hypergraphs/reference/memory.md),
      select contexts where the most likely next state differs from
      (`TRUE`) or agrees with (`FALSE`) the first-order prediction. The
      default ranking is `sort_by = "kl"`.

  `type`

  :   For
      [`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md)
      anomalies and pathways, choose `"all"`, `"over"` or `"under"`. The
      default follows the fit.

  `order_by`

  :   Rank HYPA tables except pathways by `"sig"`, `"ratio"`, `"freq"`
      or `"path"`. The default follows the fit. See
      [`hg_get.net_hypa()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hypa.md).

  **Markov stability from
  [`hg_markov_stability()`](https://pak.dynasite.org/hypergraphs/reference/hg_markov_stability.md)**

  `from`

  :   Starting states for `"passage_time"`. Omit to include every state.

  `to`

  :   Destination states for `"passage_time"`. Omit to include every
      state.

  `decreasing`

  :   When `sort_by` names a column, order descending (`TRUE`, default)
      or ascending (`FALSE`).

  **Simplicial complexes and persistence**

  `dimension`

  :   Select one dimension for simplices, validation sets or persistent
      homology. Dimension 0 denotes vertices in a complex or components
      in homology.

  `normalized`

  :   For simplicial `"degree"`, divide each count by its maximum
      possible value (`TRUE`) or keep counts (`FALSE`, default).

  `sort_by`

  :   Use `"persistence"` on the persistence table to list the
      longest-lived features first.

  `k`

  :   For a persistence landscape, select one positive integer level.
      The default returns all levels.

- sort_by:

  Order by a column supported by the selected table. For a hypergraph,
  use `"size"` or `"weight"` for edges, `"degree"` for nodes and
  `"weight"` for memberships. A pairwise network accepts `"weight"` for
  edges and `"degree"` or `"strength"` for nodes. These rankings put the
  largest value first. Leave `NULL` for the original order.

- top:

  Positive integer limiting rows after filtering and sorting. The
  default `NULL` returns all rows. For grouped
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) and
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  fits, the limit applies within each group. Snapshots, motif tests,
  memory communities and comparisons of community fits do not accept
  `top`.

## Value

A base `data.frame`, one row per observation of the selected table. An
object of a class without a method raises `hypergraphs_bad_input`,
naming the class.

## Tables by class

The first table listed is the default.

- `net_hg` (hypergraphs):

  `"edges"`, `"nodes"`, `"memberships"`, `"sets"`, `"state_counts"`,
  `"edge_data"`; see
  [`hg_get.net_hg()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.net_hg.md).

- `text_hypergraph`:

  `"weights"`, `"documents"`, `"vocabulary"`, `"sentences"`; see
  [`hg_get.text_hypergraph()`](https://pak.dynasite.org/hypergraphs/reference/hg_get.text_hypergraph.md).

- `net_temporal_hypergraph`:

  `"memberships"`, `"edges"`, `"nodes"`.

- `net_hg_snapshots`
  ([`hg_snapshots()`](https://pak.dynasite.org/hypergraphs/reference/hg_snapshots.md)):

  One row of sizes per snapshot. Leave `what` as `NULL`.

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
  on a hypergraph):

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
  ([`hypa()`](https://pak.dynasite.org/hypergraphs/reference/hypa.md) on
  sequences):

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
  on a hypergraph):

  `"nodes"`, one row per node and measure.

- `hypergraphs_memory_group` and `hypergraphs_bootstrap_group`:

  Tables of
  [`hon()`](https://pak.dynasite.org/hypergraphs/reference/hon.md) and
  [`hg_bootstrap()`](https://pak.dynasite.org/hypergraphs/reference/hg_bootstrap.md)
  respectively, stacked by group.

- `hypergraphs_comparison`
  ([`hg_compare()`](https://pak.dynasite.org/hypergraphs/reference/hg_compare.md)):

  `"edges"`, `"global"`.

- `hypergraphs_memory_communities`
  ([`hg_communities()`](https://pak.dynasite.org/hypergraphs/reference/hg_communities.md)
  on a memory network):

  `"states"`, `"physical"`, `"modules"`, `"trials"`, `"first_order"`,
  `"codelength"`.

- `hypergraphs_summary`
  ([`summary()`](https://rdrr.io/r/base/summary.html) of a result):

  one table per part of the summary, named as printed.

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

seqs <- list(c("a", "b", "c", "a", "b", "c"), c("x", "b", "d", "x", "b", "d"))
net <- hon(seqs, max_order = 2)
hg_get(net, what = "rules", sort_by = "count", top = 2)
#>     path from to count probability from_order to_order
#> 1 a -> b    a  b     2         1.0          1        1
#> 2 b -> c    b  c     2         0.5          1        1
hg_get(net, what = "pathways", min_count = 1, min_prob = 0.1)
#> [1] pathway
#> <0 rows> (or 0-length row.names)
hg_get(mogen(seqs, max_order = 2), what = "paths", k = 2)
#>   k   path count proportion
#> 1 2 a -> b     2        0.2
#> 2 2 b -> c     2        0.2
#> 3 2 b -> d     2        0.2
#> 4 2 x -> b     2        0.2
#> 5 2 c -> a     1        0.1
#> 6 2 d -> x     1        0.1

groups <- hon(rep(seqs, 4), group = rep(c("A", "B"), 4), max_order = 2)
test <- hg_compare(groups, n_perm = 19, seed = 1)
hg_get(test, significant = TRUE, sort_by = "p_adj")
#>  [1] from          to            order         count         count_A      
#>  [6] count_B       probability_A probability_B diff          p_value      
#> [11] p_adj         significant   n_perm_used  
#> <0 rows> (or 0-length row.names)
```
